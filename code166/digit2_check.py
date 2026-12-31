"""Finite checks of the all-prime digit theorem (standard Python 3)."""
from fractions import Fraction
from math import comb

def ordp(n,p):
    assert n>0
    v=0
    while n%p==0:
        n//=p
        v+=1
    return v

def vf(n,p):
    t=0
    while n:
        n//=p
        t+=n
    return t

def vr(n,d,l,p):
    return ordp(l,p)+vf(d*n+l-1,p)-vf(n,p)-vf((d-1)*n+l,p)

def evaluate(d,l,p):
    m=d-1
    all_gauss=True
    for r in range(p):
        u=(d*r+l-1)//p
        v=(m*r+l)//p
        ex={}
        for a,t,T,s in [(d,l-1,u,1),(m,l,v,-1)]:
            for j in range(min(t,T)+1,max(t,T)+1):
                y=Fraction(j,a)
                if y.denominator%p:
                    ex[y]=ex.get(y,0)+(s if T>t else -s)
        if any(f<0 for f in ex.values()):
            return False,False
        def h(a,n):
            return vf(n,p)-vf(n//(p**ordp(a,p)),p)
        if u-v+h(d,u)-h(d,l-1)+h(m,l)-h(m,v)<0:
            all_gauss=False
    return True,all_gauss

def test(d,l,p):
    m=d-1
    H=(l-1)//d
    base=(l==1 and (m<=2 or m==p**ordp(m,p)))
    extra=(l>=2 and d==p**ordp(d,p) and
           ((H==0 and l>=d-2) or (H>0 and l<m*(H+1))))
    bounded,gauss=evaluate(d,l,p)
    assert bounded==(base or extra)
    gauss_rule=(l==1 and m in (1,2,p)) or (l>=2 and d==p and l in (p-2,p-1))
    assert gauss==gauss_rule
    if not bounded:
        return
    integer=base or (l>=2 and d==p**ordp(d,p) and (l==d-1 or (d==p and l==d-2)))
    values=all(vr(k*p+r,d,l,p)>=vr(k,d,l,p) for k in range(d*d) for r in range(p))
    assert integer==values, (d,l,p)

count=0
for p in [2,3,5,7]:
    for d in range(2,25):
        for l in range(1,4*d+1):
            test(d,l,p)
            count+=1
    for d in [2,3,4,5,7,8,9,16]:
        for l in range(4*d+1,d*d+2):
            test(d,l,p)
            count+=1
print('Boundedness, Gauss norm criterion and finite valuation samples:',count,'triples')

# Direct check of the delayed pole in Section 4, using the original binomial formula.
def raney74(n):
    value, remainder = divmod(4*comb(7*n+4, n), 7*n+4)
    assert remainder == 0
    return value

failures = []
for k in range(49):
    denominator = raney74(k)
    for r in range(7):
        q = Fraction(raney74(7*k+r), denominator)
        valuation = ordp(q.numerator, 7) - ordp(q.denominator, 7)
        if r == 6:
            assert valuation == 1 - ordp(6*k+5, 7)
        if valuation < 0:
            failures.append((k, r, valuation))
assert failures == [(40, 6, -1)]
print("p=D=7, l=4, 0 <= k < 49: negative (k, r, valuation)", failures)

def block(p,D,l,depth,s,target):
    nterms=3*target
    b=p**depth
    mx=(nterms*b)*D+l
    vp=[0]*(mx+1)
    unit=[1]*(mx+1)
    M=p**s
    for j in range(1,mx+1):
        i=ordp(j,p)
        vp[j]=vp[j-1]+i
        unit[j]=unit[j-1]*(j//(p**i))%M
    def R(n):
        inds=[D*n+l-1,n,(D-1)*n+l]
        v=vp[inds[0]]-vp[inds[1]]-vp[inds[2]]
        u=unit[inds[0]]*pow(unit[inds[1]]*unit[inds[2]],-1,M)%M
        return v,u
    def term(k,c):
        a,b1=R(k*b+c)
        t,h=R(k)
        assert a>=t
        return pow(p,a-t,M)*b1*pow(h,-1,M)%M
    z=[tuple(term(k,c) for c in range(b)) for k in range(nterms)]
    assert z[:2*target]==z[target:]
    assert z[:target]!=z[target//p:target+target//p]
    print(p,D,l,depth,s,target,nterms)

print('p D l depth s period terms')
for p,D,l,depth,s,t in [
    (2,2,1,3,4,16),(2,3,1,3,5,32),(2,5,1,2,4,32),(2,9,1,2,4,64),
    (2,4,3,3,4,32),(2,8,7,2,4,64),(2,16,15,2,3,64),(3,9,8,2,3,81),
    (3,27,26,2,2,81),(3,3,2,3,3,27),(5,5,3,2,2,25),(5,25,24,2,1,25),
    (7,7,6,2,2,49),(5,2,1,3,2,25),(3,3,1,3,2,9)]:
    block(p,D,l,depth,s,t)
