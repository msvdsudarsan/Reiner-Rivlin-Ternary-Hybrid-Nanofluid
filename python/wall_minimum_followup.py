"""Follow-up for the 13 cases of wall_minimum_grid.py that stopped early.
Smaller lambda steps taken from the previous solution (natural continuation, with parameter switching
in F'(0) as fallback) carry all of them to 0.99*lambda_c, or to the 420 s limit.
Output: ../data/verification/wall_minimum_followup.csv.  Run from the python directory (about 30 minutes)."""
# Natural continuation in lambda; if it stalls, switch to the wall derivative a=F'(0) as parameter until
# natural continuation can resume. Records where the wall stops or resumes being the minimum of F.
import sys, time, csv, types
import numpy as np
from scipy.integrate import solve_bvp
import os
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "data", "verification")
from compatible_model import solve, rhs
G=np.linspace(0,30,3001)
def stats(t):
    F=t.sol(G)[0]; return F.min()<F[0]-1e-6, float(F[0]-F.min()), float((1.0-0)) 
def follow(K,S,tmax=420.0):
    lc=1/(2*K); t0=time.time()
    prev=None; lam=0.0; step=0.25; mode="nat"; dip=[]; maxdip=0.0; switches=0; last=None
    # initial solution at small lambda
    t=solve(K,S,-0.01,"compatible",None,1e-7,L=30.0)
    if t.status: return dict(status="init-fail")
    prev=t; lam=-0.01
    while lam>0.99*lc and time.time()-t0<tmax:
        if mode=="nat":
            l2=max(lam-step,0.99*lc)
            t=solve(K,S,l2,"compatible",prev,1e-7,L=30.0,max_nodes=300000)
            if t.status:
                step/=2
                if step<2e-3: mode="sw"; switches+=1; step=0.25
                continue
            prev=t; lam=l2; step=min(step*1.5,max(1.0,abs(lc)/20))
        else:
            x,y=prev.x,prev.y; a=y[1][0]
            ok=False
            for sgn in (+1,-1):
                d=0.02*max(1,abs(a)); 
                an=a+sgn*d
                bc=lambda ya,yb,par,an=an: np.array([ya[0]-par[0],ya[2]-1,ya[4]+S,yb[0],yb[2],ya[1]-an])
                s=solve_bvp(lambda tt,u,par: rhs(tt,u,K,"compatible"),bc,x,y,p=np.array([lam]),tol=1e-6,max_nodes=300000)
                if s.success and s.p[0]<lam: ok=True; break
            if not ok: return dict(status="switch-stall",lam=lam,lc=lc,switches=switches,maxdip=maxdip)
            # follow in direction sgn
            x,y,p,a=s.x,s.y,s.p,an; d=0.05*max(1,abs(a)); resumed=False
            while time.time()-t0<tmax:
                lamn=float(p[0]); prev=types.SimpleNamespace(x=x,y=y); lam=lamn
                Fv=prev.y[0] if False else None
                # try resume natural
                t=solve(K,S,lam-0.1,"compatible",prev,1e-7,L=30.0,max_nodes=300000)
                if not t.status: prev=t; lam=lam-0.1; mode="nat"; step=0.25; resumed=True; break
                an=a+sgn*d
                bc=lambda ya,yb,par,an=an: np.array([ya[0]-par[0],ya[2]-1,ya[4]+S,yb[0],yb[2],ya[1]-an])
                s=solve_bvp(lambda tt,u,par: rhs(tt,u,K,"compatible"),bc,x,y,p=p,tol=1e-6,max_nodes=300000)
                if not s.success: d/=2; 
                else:
                    if s.p[0]>p[0]+1e-9 and abs(s.p[0]-p[0])>1e-6: return dict(status="TURNING-POINT",lam=float(p[0]),lc=lc,switches=switches,maxdip=maxdip)
                    x,y,p,a=s.x,s.y,s.p,an; d=min(d*1.3,0.5*max(1,abs(a)))
                if d<1e-6: return dict(status="switch-stall2",lam=lam,lc=lc,switches=switches,maxdip=maxdip)
            if not resumed: break
        F=prev.sol(G)[0]; dp=float(F[0]-F.min()); 
        if dp>1e-6: dip.append(lam)
        maxdip=max(maxdip,dp)
    F=prev.sol(G)[0]; D=1-2*K*F
    return dict(status="reached" if lam<=0.99*lc+1e-9 else "timeout",lam=lam,lc=lc,frac=lam/lc,wall_min_final=bool(F.min()>=F[0]-1e-6),minD=float(D.min()),
                Fp0=float(prev.y[1][0]),maxdip=maxdip,dip_from=(min(dip)/lc if dip else None),dip_to=(max(dip)/lc if dip else None),switches=switches)
CASES = [(-0.02, 0.0), (-0.02, 0.5), (-0.02, 1.0), (-0.02, 1.5), (-0.02, 2.0), (-0.02, 3.0), (-0.02, 5.0),
         (-0.05, 0.0), (-0.05, 0.5), (-0.05, 1.0), (-0.05, 5.0), (-0.1, 0.0), (-0.1, 3.0)]
if __name__ == "__main__":
    rows = [("K", "S", "lambda_c", "status", "fraction_reached", "wall_is_min_at_end", "min_1_minus_2KF", "max_dip", "dip_from_frac", "dip_to_frac")]
    for K, S in CASES:
        r = follow(K, S); print(K, S, r, flush=True)
        rows.append((K, S, r.get("lc"), r["status"], r.get("frac"), r.get("wall_min_final"), r.get("minD"), r.get("maxdip"), r.get("dip_from"), r.get("dip_to")))
    csv.writer(open(os.path.join(OUT, "wall_minimum_followup.csv"), "w", newline="")).writerows(rows)
