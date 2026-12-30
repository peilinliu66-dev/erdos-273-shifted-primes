# Numerical search for integral trial certificates, with greedy row separation.
import numpy as np
from scipy.optimize import linprog
from math import ceil
def support(R,C,u,v,lm,a,limit=31):
    # Supply R copies of the good slope v and C copies of the bad slope u.
    # Return only a maximizer, never a numerical lower bound.
    i=0 if R else limit;j=0 if C else limit
    s=y=b=0
    while i<limit or j<limit:
        good=i<limit and (j>=limit or v-a*i>=u-a*j)
        n,k,w=(R,i,v) if good else (C,j,u)
        if w-a*k<=lm*(2*y+1):break
        if lm>0:n=min(n,ceil((w-a*k-lm)*(0.5/lm))-y)
        if n<=0:break
        if good:i+=1;s+=n
        else:j+=1
        y+=n;b+=k*n
        if n<(R if good else C):break
    return s,y,b
def cuts(x,r,d,j,full=False):
    a,lm=x[:2]
    for i,((g,L),_) in enumerate(r.items()):
        q=3*i+2;m=(g+1)*d//4
        C=max(0,m-(j*m+7)//8-L)
        h,alpha,u=x[q:q+3];v=alpha+u
        for t in range(L+1):
            s,y,b=support(t,C,u,v,lm,a) if t<L else support(m,0,u,v,lm,a)
            value=alpha*s+u*y-h-a*b-lm*y*y-t
            if full or value>1e-8:
                yield (q,s,y,b,t),value
def test(r,b,t,d,j):
    n=3*len(r)+2
    obj=np.empty(n);obj[:2]=b,t
    for i,(_,z) in enumerate(r.items()):
        q=2+3*i
        obj[q:q+3]=z[0],-z[1],-z[2]
    cap=[(0,1),(0,2)]+[(0,None),(0,1),(0,10)]*len(r)
    scale=max(abs(obj));obj/=scale
    x=np.zeros(n);x[0]=.4;x[1]=.1
    x[3::3]=.8;x[4::3]=.6
    st=set()
    for it in range(30):
        work=list(cuts(x,r,d,j,it==0));pre=len(st)
        st.update(z for z,_ in work)
        if pre==len(st):break
        A=np.zeros((len(st),n+1))
        for k,(q,s,y,b0,t0) in enumerate(st):
            A[k,0]=-b0;A[k,1]=-y*y
            A[k,q:q+3]=-1,s,y
            A[k,-1]=t0
        res=linprog(obj,A_ub=A[:,:-1],b_ub=A[:,-1],bounds=cap,method='highs',options={'threads':1,'primal_feasibility_tolerance':1e-9})
        assert res.success,res.message
        x=res.x
    x[2::3]=0
    for (q,s,y,b0,t0),v in cuts(x,r,d,j,True):
        if v>x[q]:x[q]=v
    return -obj.dot(x)*scale,it,x
