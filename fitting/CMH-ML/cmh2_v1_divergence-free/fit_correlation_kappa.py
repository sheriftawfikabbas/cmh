#!/usr/bin/env python3
"""Fit production CMH2 kappa against the complete Cu-wire BS profile.

Receiver k_i and p_i are recomputed at EVERY trial kappa. Only the
kappa-independent microscopic screening/potential tables are reused. The
field and comparator use the published infinite-wire/Oseen benchmark.
No free amplitude multiplier is fitted. Kappa and all inputs are SI.
Run in detached tmux; see validation/run_kappa_refit.sh.
"""
from __future__ import annotations
import argparse
import gc
import json
import time
from pathlib import Path
import numpy as np
from scipy.optimize import minimize_scalar
import wire_lattice as wire


class WireProfile:
    """Geometry factors of the unchanged infinite-wire observation protocol."""
    def __init__(self, table, points=200):
        self.table=table
        R=table["R"]
        self.x=np.linspace(-10*(R+1)*wire.H,0.,points)+.37*wire.H
        active=(table["ion"]+table["ele"])>0
        sx=(table["I"]*wire.H)[active];sz=(table["J"]*wire.H)[active]
        dx=self.x[:,None]-sx[None];dz=np.broadcast_to(-sz[None],dx.shape)
        r2=dx*dx+dz*dz
        self.mx=(2/wire.B)*dz/r2;self.mz=(-2/wire.B)*dx/r2
        ex=(table["I"]*wire.H)[table["ele"]>0]
        ez=(table["J"]*wire.H)[table["ele"]>0]
        dx=self.x[:,None]-ex[None];dz=np.broadcast_to(-ez[None],dx.shape)
        r2=dx*dx+dz*dz
        pref=wire.cm.MU0*(-wire.cm.QE/wire.B)/(2*np.pi)
        self.bs=pref*np.stack([(dz/r2).sum(1),(-dx/r2).sum(1)],1)
        self.norm2=float((self.bs*self.bs).sum())
        table["logP"]=np.log(table["P"])

    def field(self,kappa):
        prep=wire.evaluate_tables(self.table,kappa)
        py=prep["potentials_T_m"][:,1]
        return kappa*np.stack([self.mx@py,self.mz@py],1)

    def metrics(self,field):
        a=field.ravel();b=self.bs.ravel()
        return dict(relative_rms_error=float(np.linalg.norm(a-b)/np.linalg.norm(b)),
            amplitude=float((a@a)/(a@b)),correlation=float((a@b)/np.sqrt((a@a)*(b@b))))

    def cost(self,kappa):
        return float(((self.field(kappa)-self.bs)**2).sum()/self.norm2)

    def profile(self,kappa):
        field=self.field(kappa)
        return dict(kappa_m=kappa,**self.metrics(field),observation_x_nm=(self.x*1e9).tolist(),
                    CMH2_field_T=field.tolist(),BS_field_T=self.bs.tolist())


def fit_profile(profile,lower=.2e-12,upper=20e-12,scan_points=21):
    """Minimize full vector-profile error in log kappa after a coarse scan."""
    start=time.perf_counter()
    def objective(logk):
        kappa=float(np.exp(logk));error=profile.cost(kappa)
        print(f"trial kappa={kappa*1e12:.10f} pm relative_rms={np.sqrt(error):.10g}",flush=True)
        return error
    grid=np.linspace(np.log(lower),np.log(upper),scan_points)
    values=np.array([objective(x) for x in grid]);best=int(values.argmin())
    if best in (0,len(grid)-1):
        raise RuntimeError("Fit scan minimum lies on boundary; widen kappa bounds")
    fit=minimize_scalar(objective,bounds=(grid[best-1],grid[best+1]),method="bounded",
                        options=dict(xatol=2e-9,maxiter=100))
    if not fit.success:
        raise RuntimeError(str(fit.message))
    kappa=float(np.exp(fit.x))
    scan=[dict(kappa_m=float(np.exp(x)),relative_rms_error=float(np.sqrt(y)))
          for x,y in zip(grid,values)]
    result=dict(kappa_fit_m=kappa,success=True,nfev=int(fit.nfev),fit_seconds=time.perf_counter()-start,
                scan=scan,minimum_profile=profile.profile(kappa),previous_calibration=profile.profile(6.31e-12))
    print("FIT",json.dumps({k:v for k,v in result.items() if not isinstance(v,(list,dict))}),flush=True)
    return result


def make_case(radius,nk,adopted=None):
    start=time.perf_counter()
    table=wire.prepare_tables(radius,nk,include_sampled=False)
    profile=WireProfile(table);fit=fit_profile(profile)
    result=dict(R=radius,halfwidth_nm=radius*wire.H*1e9,table_points=nk,
                table_seconds=table["prepare_seconds"],**fit)
    if adopted is not None:
        result["common_calibration"]=profile.profile(adopted)
    result["seconds"]=time.perf_counter()-start
    return result


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path,required=True)
    parser.add_argument("--convergence",default="256,512,1024")
    parser.add_argument("--validation-points",type=int,default=512)
    parser.add_argument("--calibration-R",type=int,default=200)
    parser.add_argument("--other-R",default="100,300")
    args=parser.parse_args();args.output.parent.mkdir(parents=True,exist_ok=True)
    data=dict(model_name="CMH2",assembly="correlation_point",status="running",
        protocol="full vector-profile least squares; infinite-wire/Oseen benchmark; no free amplitude",
        recalculated_per_trial="receiver k_i and microscopic p_i",ion_charge_e=5.842,bond_m=wire.B,
        calibration_R=args.calibration_R,previous_kappa_m=6.31e-12,convergence=[],validation=[])
    def save():
        args.output.write_text(json.dumps(data,indent=2,allow_nan=False)+"\n")
    save()
    for nk in map(int,args.convergence.split(",")):
        data["convergence"].append(make_case(args.calibration_R,nk));save();gc.collect()
    adopted=data["convergence"][-1]["kappa_fit_m"]
    if len(data["convergence"])>=2:
        change=abs(adopted/data["convergence"][-2]["kappa_fit_m"]-1)
        data["last_grid_relative_kappa_change"]=change
        if change>.005:
            raise RuntimeError("Calibration not converged to 0.5%; refine lookup table")
    data["adopted_kappa_m"]=adopted
    for radius in map(int,args.other_R.split(",")):
        data["validation"].append(make_case(radius,args.validation_points,adopted));save();gc.collect()
    data["status"]="complete";save();print("ADOPTED KAPPA",adopted,"m",flush=True)


if __name__=="__main__":
    main()
