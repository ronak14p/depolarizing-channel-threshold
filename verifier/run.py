#!/usr/bin/env python3
"""Certify a finite qubit input using integer matrices and interval logarithms."""
import json
import math
from fractions import Fraction as F
from pathlib import Path

import numpy as np
from mpmath import iv

BITS = 448
B = 1 << BITS
iv.dps = 160

def require(ok, message):
    if not ok:
        raise ValueError(message)

def ball(x):
    x = F(x)
    return iv.mpf(x.numerator) / x.denominator

def root_ratio(a, b):
    return math.isqrt((a * B * B) // b)

def kraus(K, D, T, h):
    """Bracket each Kraus amplitude by propagating probabilities away from a mode."""
    loss = np.zeros((K,K),dtype=object)
    amp = np.zeros((D,K),dtype=object)
    a,b=T.numerator,T.denominator
    c,d=h.numerator,h.denominator
    for i in range(K):
        for mode,size,data in ((min(i,(i+1)*(b-a)//b),i+1,loss),
                               (min(D-1,i*(d-c)//c),D,amp)):
            is_loss=data is loss
            if is_loss:
                prob=F(math.comb(i,mode)*(b-a)**mode*a**(i-mode),b**i)
            else:
                prob=F(math.comb(i+mode,mode)*c**(i+1)*(d-c)**mode,d**(i+1+mode))
            peak=(prob.numerator << (4*BITS))//prob.denominator
            for direction in (-1,1):
                w=peak
                for t in range(mode,-1 if direction<0 else size,direction):
                    data[t,i]=math.isqrt(w) >> BITS
                    k=t-1 if direction<0 else t
                    if k<0 or k+1>=size:
                        break
                    num,den=((i-k)*(b-a),(k+1)*a) if is_loss else ((i+k+1)*(d-c),(k+1)*d)
                    if direction<0:
                        num,den=den,num
                    require(0<num<=den,'outward probability recurrence')
                    w=w*num//den
    return loss, amp

def gaussian_blocks(claim,p,q):
    K, D = claim['input_cutoff']+1, claim['output_dimension_regular']
    eta = 1-4*p/3
    h = 2*eta/(1+eta)
    L,A = kraus(K,D,eta*h,h)
    words = np.zeros((2,K),dtype=object)
    for a, prior in enumerate([q,1-q]):
        u=claim['words_by_residue'][a]
        require(len(u)==len(range(a,K,3)) and all(type(x) is int for x in u),
                'incorrect codeword support')
        norm=sum(x*x for x in u)
        for i,x in zip(range(a,K,3),u):
            words[a,i]=(1 if x>=0 else -1)*root_ratio(prior.numerator*x*x,
                                                      prior.denominator*norm)
    blocks={}
    for a,b in ((0,0),(1,1),(0,1)):
        for r in range(3):
            ia=np.arange((r+a)%3,D,3)
            ib=np.arange((r+b)%3,D,3)
            out=np.zeros((len(ia),len(ib)),dtype=object)
            for t0 in range(3):
                ja=np.arange((r+a-t0)%3,K,3)
                jb=np.arange((r+b-t0)%3,K,3)
                ell=np.arange((t0-r)%3,K,3)
                def lost(indices,word):
                    inp=indices[:,None]+ell
                    return ((inp<K)*words[word,inp%K]*L[ell,inp%K]) >> BITS
                mid=(lost(ja,a) @ lost(jb,b).T) >> BITS
                for t in range(t0,D,3):
                    i=int((ja[0]+t-ia[0])//3)
                    j=int((jb[0]+t-ib[0])//3)
                    n=min(len(ja),len(ia)-i)
                    m=min(len(jb),len(ib)-j)
                    if min(n,m)<=0:
                        break
                    out[i:i+n,j:j+m]+=(mid[:n,:m]*A[t,ja[:n],None]*A[t,jb[:m]]) >> (2*BITS)
            blocks[a,b,r]=out
    return blocks

def tridiagonal(matrix):
    """Rational orthogonal reflections with exact checks on discarded entries."""
    M=matrix.copy()
    require(np.array_equal(M,M.T),'matrix is not symmetric')
    n=len(M)
    diag=[]; off=[]
    for k in range(n-1):
        diag.append(M[k,k])
        x=M[k+1:,k].copy()
        length=math.isqrt(x@x)
        if not length:
            off.append(0)
            continue
        w=x.copy()
        w[0]+=length if x[0]>=0 else -length
        den=w@w
        y=x*den-2*(w@x)*w
        off.append(y[0]//den)
        require(all(abs(z)<=3*den for z in y[1:]),'excess reflection residue')
        # Approximate the exact rational orthogonal transform of the trailing matrix.
        C=M[k+1:,k+1:]
        # Round the unit vector and use two rank-one updates on the binary grid.
        v=(w*(B*B))//math.isqrt(den*B*B)
        z=(2*(C@v)) >> BITS
        gamma=(v@z) >> BITS
        u=z-((gamma*v) >> BITS)
        vu=np.outer(v,u)
        C-=(vu+vu.T) >> BITS
    diag.append(M[-1,-1])
    return diag,off

def eigen_boxes(matrix, uncertainty):
    d,e=tridiagonal(matrix)
    n=len(d)
    e2=[x*x for x in e]
    def negative_count(x):
        pivot=d[0]-x
        if pivot==0:
            pivot=1
        count=int(pivot<0)
        for a,b in zip(d[1:],e2):
            pivot=a-x-b//pivot
            if pivot==0:
                pivot=1
            count+=int(pivot<0)
        return count
    # Count is exact for a matrix within two grid units of the tridiagonal.
    # Reuse each count across all eigenvalues in the same bisection node.
    bins=[(-B,2*B,0,n)]
    out=[]
    stop=1<<30
    radius=uncertainty+1000*n**3+2
    while bins:
        lo,hi,start,end=bins.pop()
        if hi-lo<=stop:
            out.extend([(max(0,lo-radius),min(B,hi+radius))]*(end-start))
            continue
        mid=(lo+hi)//2
        rank=max(start,min(end,negative_count(mid)))
        if rank>start:
            bins.append((lo,mid,start,rank))
        if end>rank:
            bins.append((mid,hi,rank,end))
    require(len(out)==n and all(0<=u<=v<=B for u,v in out),'invalid spectrum enclosure')
    return out

def entropy_term(lo,hi):
    require(0<=lo<=hi<=B,'invalid probability')
    x,y=ball(F(lo,B)),ball(F(hi,B))
    if hi==0:
        return iv.mpf(0)
    if lo==0:
        require(y<ball(F(1,4)),'unexpected wide near-zero interval')
        return iv.mpf([0,(-y*iv.log(y)/iv.log(2)).b])
    z=iv.mpf([x.a,y.b])
    return -z*iv.log(z)/iv.log(2)

def finite_error(p,K,D,M):
    """Entrywise budget from the spin-sector loss/cloner proof in the report."""
    eta=1-4*p/3; h=2*eta/(1+eta); T=eta*h
    delta=F(1,10**180)
    require(eta-delta>F(1,2) and min(h,1-h,T,1-T)>F(1,10),'factor range')
    require(F(4*(D+K+4),M)<delta and delta<F(1,100),'population too small')
    bad=F(20,M*delta**2)
    # Every probability factor lies within 50 delta of 1 relatively.
    # Both direct and inverse factors are covered by the 100 delta envelope.
    factors=2*(K+D+4)
    require(factors*100*delta < F(1,2),'factor product budget')
    rel=2*factors*100*delta
    entry=(K+1)*D*rel+2*bad
    # The RB erasure block uses up to D entries. B output takes a partial trace.
    return 4*(D+1)**2*entry

def endpoint(x):
    sign,man,exp,bc=x
    require(bc>=0,'nonfinite interval endpoint')
    return (-1 if sign else 1)*F(man)*F(2)**exp

def rational_box(x):
    a,b=map(endpoint,x._mpi_)
    scale=10**118
    return [F(math.floor(a*scale),scale),F(math.ceil(b*scale),scale)]

def converse(p):
    # Kianvash, Fanizza and Giovannetti, Eq. (49), plus their convexification.
    x=F(7,50)
    require(x<p<F(1,4),'outside interpolation interval')
    c=ball(F(1,25))
    b=iv.sqrt(ball(x/3)-c*c)
    a=iv.sqrt(ball(1-x)-3*b*b)
    gap=iv.sqrt((a-c)**2+12*b*b)
    eig=[c*c,c*c,((a+c+gap)/2)**2,((a+c-gap)/2)**2]
    def H(values):
        return -sum(v*iv.log(v)/iv.log(2) for v in values)
    rate=(1-H([ball(1-x)]+[ball(x/3)]*3)+H(eig))*ball((1-4*p)/(1-4*x))
    upper=rational_box(rate)[1]
    # The primal trace norm and swap dual for two Choi copies agree exactly.
    f=1-p
    triplet=(1+2*f)/6
    singlet=(1-2*f)/2
    require((3*abs(triplet)+abs(singlet))**2==(2*f)**2,'Rains dual mismatch')
    return F(math.ceil(10**6*upper),10**6)

def main():
    claim=json.loads(Path(__file__).with_name('claim.json').read_text())
    p=F(claim['p']);q=F(claim['prior']);M=int(claim['block_length'])
    K=claim['input_cutoff'];D=claim['output_dimension_regular']
    require(0<p<F(1,4) and 0<q<1 and 1<K<1200 and 3<D<1200 and M>K,'domain')
    blocks=gaussian_blocks(claim,p,q)
    physical=finite_error(p,K,D,M)
    # Actual Gaussian regular entries have error <= D*(16*(K+1)+20)/B.
    # Taking a trace for erasure or summing two reference diagonals is included.
    budget=4*(D+1)**2*D*(16*(K+1)+20)+math.ceil(B*physical)+8
    require(budget<B//10**116,'matrix budget too large')
    info=iv.mpf(0)
    for r in range(3):
        U=blocks[0,0,r]; V=blocks[0,1,r]; W=blocks[1,1,r]
        for sign,matrix in ((1,U+blocks[1,1,(r-1)%3]),(-1,np.block([[U,V],[V.T,W]]))):
            info+=sign*sum(entropy_term(a,b) for a,b in eigen_boxes(matrix,budget))
    tails=[]
    for a,prior in enumerate([q,1-q]):
        tails.append(math.floor(B*prior)-sum(np.trace(blocks[a,a,r]) for r in range(3)))
    for sign,t in [(1,sum(tails)),(-1,tails[0]),(-1,tails[1])]:
        info+=sign*entropy_term(max(0,t-budget),min(B,t+budget))
    lo,hi=rational_box(info)
    require(lo>0,'coherent information lower endpoint does not prove positivity')
    require(list(map(F,claim['threshold_interval']))==[p,F(1,4)],'threshold mismatch')
    require(p-F(claim['published_comparison_p'])==F(claim['gain_over_comparison'])>0,
            'published-point comparison mismatch')
    expected=list(map(F,claim['decoded_block_Ic_enclosure']))
    require(0<expected[0]<=lo<=hi<=expected[1],'declared enclosure mismatch')
    print(json.dumps({'interval':[str(p),'1/4'],'p':str(p),'block_length':str(M),
        'decoded_block_Ic_bits':[str(lo),str(hi)],
        'Q_interval_qubits_per_use':[str(lo/M),str(converse(p))]},sort_keys=True))
if __name__=='__main__':
    main()

