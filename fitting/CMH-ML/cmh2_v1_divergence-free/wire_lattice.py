"""Production CMH2 square/rectangular lattice wire with microscopic column sums.

The partners are discrete lattice particles. Poisson/Bessel column summation
uses eight nonzero harmonics; the radial-potential integral and log-k lookup
are numerical approximations. compare() uses the infinite-wire Oseen limit;
GSOI_gpu.py instead evaluates the exact point kernel on a finite wire.
Screening tables can be reused across kappa trials, but receiver ranges and
potentials must be evaluated anew for every trial.
"""
import sys, time, json
from pathlib import Path
import numpy as np
from scipy.special import k0,k1
from scipy.signal import fftconvolve
sys.path.insert(0, str(Path(__file__).resolve().parent / "molecules"))
import cmh2_molecular as cm
B=.3e-9
H=B/2
def columns(ks,rho):
    y=np.zeros_like(rho)
    dy=np.zeros_like(rho)
    good=rho>0
    rr=rho[good]
    for harmonic in range(9):
        beta=np.sqrt(ks**2+(2*np.pi*harmonic/B)**2)
        fac=2/B*(1 if harmonic==0 else 2)
        # Beyond beta*rho=50 the omitted Bessel terms are <1e-21.
        # Higher reciprocal harmonics only matter near the column; avoid
        # evaluating exponentially vanishing terms over the full wire grid.
        selected=beta*rr<50 if harmonic else np.ones(len(rr),bool)
        yy=np.zeros_like(rr);ddy=np.zeros_like(rr)
        yy[selected]=fac*k0(beta*rr[selected])
        ddy[selected]=-fac*beta*k1(beta*rr[selected])
        y[good]+=yy
        dy[good]+=ddy
    y[~good]=-2/B*np.log1p(-np.exp(-ks*B))
    return y,dy

def interp(stack,kmap,grid):
    x=np.log(kmap).ravel();lg=np.log(grid)
    j=np.clip(np.searchsorted(lg,x)-1,0,len(lg)-2)
    f=(x-lg[j])/(lg[j+1]-lg[j]);ids=np.arange(len(j))
    a=stack.reshape(len(grid),-1)
    return ((1-f)*a[j,ids]+f*a[j+1,ids]).reshape(kmap.shape)

def prepare_tables(R, NK=512, charge=5.842, Rz=None, include_sampled=True):
    Rz = R if Rz is None else Rz
    Q = charge
    start=time.time()
    # Very thin test wires can require much longer receiver ranges.
    kg=np.geomspace(1e5 if min(R,Rz)<20 else 1e8,1e11,NK)
    idx=np.arange(-R-1,R+2)
    I,J=np.meshgrid(idx,np.arange(-Rz-1,Rz+2),indexing='ij')
    ion=((I%2==0)&(J%2==0)&(abs(I)<=R)&(abs(J)<=Rz)).astype(float)
    ele=((I%2!=0)&(J%2!=0)).astype(float)
    off=np.arange(-2*R-4,2*R+5)
    DI,DJ=np.meshgrid(off,np.arange(-2*Rz-4,2*Rz+5),indexing='ij')
    unique,rev=np.unique((DI*DI+DJ*DJ).ravel(),return_inverse=True)
    rho=np.sqrt(unique)*H
    tabshape=(NK,)+ion.shape
    P=np.empty(tabshape); FP=np.empty(tabshape)
    CX=np.empty(tabshape) if include_sampled else None
    CZ=np.empty(tabshape) if include_sampled else None
    integ=np.zeros_like(rho);integd=np.zeros_like(rho)
    oldy=olddy=None
    for t in reversed(range(NK)):
        ks=kg[t];y,dy=columns(ks,rho)
        if oldy is not None:
            dl=np.log(kg[t+1]/ks)
            mid=np.sqrt(ks*kg[t+1]);ym,dym=columns(mid,rho)
            # Simpson integration in log(k), independently of the spatial FFT.
            integ+=(y/ks+4*ym/mid+oldy/kg[t+1])*dl/6
            if include_sampled:
                integd+=(dy/ks+4*dym/mid+olddy/kg[t+1])*dl/6
        f=ks*integ;df=ks*integd
        Y=y[rev].reshape(DI.shape)
        F=f[rev].reshape(DI.shape)
        W=np.zeros_like(rho)
        np.divide(-df,rho,out=W,where=rho>0)
        WK=W[rev].reshape(DI.shape)
        yi=fftconvolve(ion,Y,mode='same');ye=fftconvolve(ele,Y,mode='same')
        P[t]=Q*yi+ye
        FP[t]=Q*fftconvolve(ion,F,mode='same')*ele+fftconvolve(ele,F,mode='same')*ion
        if include_sampled:
            kx=DJ*H*WK;kz=-DI*H*WK
            CX[t]=Q*fftconvolve(ion,kx,mode='same')*ele+fftconvolve(ele,kx,mode='same')*ion
            CZ[t]=Q*fftconvolve(ion,kz,mode='same')*ele+fftconvolve(ele,kz,mode='same')*ion
        oldy,olddy=y,dy
        if t%32==0: print('R',R,'table',NK-t,'/',NK,'seconds',time.time()-start,flush=True)
    return dict(R=R,Rz=Rz,NK=NK,Q=Q,kg=kg,I=I,J=J,ion=ion,ele=ele,
                P=P,FP=FP,CX=CX,CZ=CZ,prepare_seconds=time.time()-start,
                numerical_scheme="Simpson log-k integral; log-linear receiver inversion/interpolation")


def evaluate_tables(table,kappa):
    """Re-solve receiver ranges and p_i at each trial kappa (SI metres)."""
    R,Rz,NK,Q=(table[x] for x in ("R","Rz","NK","Q"))
    kg,I,J,ion,ele,P,FP,CX,CZ=(table[x] for x in ("kg","I","J","ion","ele","P","FP","CX","CZ"))
    KAP=kappa
    target=3/KAP
    active=(ion+ele)>0
    if np.any(P[0][active]<=target) or np.any(P[-1][active]>=target):
        raise ValueError("Screening root outside lookup table; widen kg")
    above=P>target
    j=np.clip(above.sum(axis=0)-1,0,NK-2).ravel();ids=np.arange(j.size)
    logp=table["logP"].reshape(NK,-1) if "logP" in table else np.log(P.reshape(NK,-1))
    frac=(logp[j,ids]-np.log(target))/(logp[j,ids]-logp[j+1,ids])
    kmap=np.exp(np.log(kg[j])+frac*np.log(kg[j+1]/kg[j])).reshape(ion.shape)
    pref=cm.PREF_C*cm.QE
    cx=(interp(CX,kmap,kg)*pref).ravel() if CX is not None else np.zeros(I.size)
    cz=(interp(CZ,kmap,kg)*pref).ravel() if CZ is not None else np.zeros(I.size)
    py=(-interp(FP,kmap,kg)*pref).ravel()
    posx=(I*H).ravel();posz=(J*H).ravel()
    selected=(ion+ele).ravel()>0
    posx,posz,cx,cz,py=[a[selected] for a in [posx,posz,cx,cz,py]]
    active_pos=np.stack([posx,np.zeros_like(posx),posz],1)
    potentials=np.stack([np.zeros_like(py),py,np.zeros_like(py)],1)
    return dict(model_name="CMH2", assembly="correlation_point", positions_m=active_pos,
                potentials_T_m=potentials, sampled_C_T=np.stack([cx,np.zeros_like(cx),cz],1),
                electron_x_m=(I*H)[ele>0], electron_z_m=(J*H)[ele>0],
                k_map_m_inv=kmap, kappa_m=KAP, R=R, Rz=Rz, grid_points=NK, electron_columns=int(ele.sum()),
                prepare_seconds=table["prepare_seconds"], has_sampled_C=CX is not None)


def prepare(R,NK=512,kappa=cm.KAPPA_CU,charge=5.842,Rz=None):
    return evaluate_tables(prepare_tables(R,NK,charge,Rz),kappa)


def compare(R, NK=512, kappa=cm.KAPPA_CU):
    """Paper benchmark: infinite-wire/Oseen limit of the point assembly."""
    return compare_prepared(prepare(R,NK,kappa))


def compare_prepared(prep):
    R,NK,kappa=prep["R"],prep["grid_points"],prep["kappa_m"]
    start=time.time()-prep["prepare_seconds"]
    KAP=kappa
    posx,posz=prep["positions_m"][:,0],prep["positions_m"][:,2]
    cx,cz=prep["sampled_C_T"][:,0],prep["sampled_C_T"][:,2]
    py=prep["potentials_T_m"][:,1]
    ex,ez=prep["electron_x_m"],prep["electron_z_m"]
    xo=np.linspace(-10*(R+1)*H,0,200)+.37*H
    old=np.zeros((len(xo),2));new=old.copy();bs=old.copy()
    for t,x in enumerate(xo):
        dx,dz=x-posx,-posz;r=np.hypot(dx,dz);ux,uz=dx/r,dz/r
        cd=cx*ux+cz*uz
        old[t]=(-KAP/B)*np.array([np.sum(-np.log(r)*cx+cd*ux),np.sum(-np.log(r)*cz+cd*uz)])
        new[t]=(2*KAP/B)*np.array([np.sum(py*dz/r**2),np.sum(-py*dx/r**2)])
        dx,dz=x-ex,-ez;r2=dx*dx+dz*dz
        bs[t]=cm.MU0*(-cm.QE/B)/(2*np.pi)*np.array([np.sum(dz/r2),np.sum(-dx/r2)])
    def metrics(v):
        a=v.ravel();t=bs.ravel()
        return dict(amplitude=(a@a)/(a@t),correlation=(a@t)/np.sqrt((a@a)*(t@t)),relative_rms_error=np.linalg.norm(a-t)/np.linalg.norm(t))
    result=dict(R=R,halfwidth_nm=R*H*1e9,kappa_m=KAP,grid_points=NK,sampled_C=metrics(old),cmh2=metrics(new),relative_change=np.linalg.norm(new-old)/np.linalg.norm(old),seconds=time.time()-start,
                observation_x_nm=(xo*1e9).tolist(), sampled_C_field_T=old.tolist(),
                CMH2_field_T=new.tolist(), BS_field_T=bs.tolist())
    print(json.dumps({k:v for k,v in result.items() if not isinstance(v,list)}),flush=True)
    return result
