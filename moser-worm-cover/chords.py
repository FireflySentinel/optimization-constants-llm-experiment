"""Integer verification of a direct convex cover by the two chains of contacts."""
from fractions import Fraction as F
from math import isqrt, lcm
from direct import triangle, require


def vector(angle, normals):
    a,b,d=angle
    require(d>0 and a*a+b*b==d*d)
    return tuple(((a*x-b*y)/d,(b*x+a*y)/d) for x,y in normals)


def branches(box, side, ray):
    """Left and right boxes in tree order. Both chains are indexed bottom up."""
    a,b,d=ray
    require(a>0 and d>0 and a*a+b*b==d*d)
    i=0 if side=='R' else 2
    lo,hi=box[i:i+2]
    require(lo is None or b*lo[0]>a*lo[1])
    require(hi is None or b*hi[0]<a*hi[1])
    low=box[:i+1]+(ray,)+box[i+2:]
    high=box[:i]+(ray,)+box[i+1:]
    return (low,high) if i==0 else (high,low)


def integral(raw, bound):
    den=lcm(bound.denominator,*(z.denominator for w,vec in raw for p in vec for z in p))
    def scale(x):
        return x.numerator*(den//x.denominator)
    terms=[(w*scale(x),w*scale(y)) for w,vec in raw for x,y in vec]
    require(sum(x for x,y in terms)==sum(y for x,y in terms)==0)
    return terms,scale(bound)


def chain(terms, B, sign, ends, width):
    """Lower bound for one chain's admissible vertical offset."""
    lo,hi=ends
    h0=0
    rays={}
    for x,y in terms:
        if sign*x>0:
            rays[F(y,sign*x)]=rays.get(F(y,sign*x),0)+sign*x
        elif x==0 and y<0 and sign==1:
            h0+=y
    def insert(t):
        if t is None:return None
        a,b,d=t
        z=F(b,a)
        rays.setdefault(z,0)
        return z
    left,right=insert(lo),insert(hi)
    order=sorted(rays)
    n=len(order)
    k=0 if left is None else order.index(left)+1
    m=n if right is None else order.index(right)
    require(0<=k<=m<=n)
    H=sum(rays.values())
    L=H if width=='H' else (B*width[0])//width[1]
    require(0<=H<B and 0<=L<B)
    def circle(x):
        return isqrt(B*B-x*x)
    C=circle(L)
    delta=isqrt(3*(B*B-L*L))
    def point(t, outer, inner):
        # Choose an integer abscissa. Only the inequalities below are used.
        a,b=t.numerator,t.denominator
        z=isqrt((B*a)**2//(a*a+b*b))
        if a<0:z=-z
        if not outer:return z
        v=max(0,min(L,(L-delta if inner else L+delta)//2))
        if a<0:return max(0,min(v,L+z))
        return min(L,max(v,z))
    best=None
    X,Y=0,h0
    for j in range(n+1):
        outer,inner=j<=m,j>=k
        u=point(order[j-1],outer,inner) if j else 0
        v=point(order[j],outer,inner) if j<n else (L if outer else B)
        x=max(u,min(X,v))
        if j==0:x=0
        require(abs(x)<B and (not outer or 0<=x<=L))
        y=Y
        if x>X:
            require(j>0)
            t=order[j-1]
            y+=(x-X)*t.numerator//t.denominator
        if x<X:
            require(j<n)
            t=order[j]
            y+=(x-X)*t.numerator//t.denominator
        if inner:d=circle(x)
        if outer:
            a=C+circle(L-x)
            d=min(a,d if inner else 2*C+circle(x))
        best=y+d if best is None else min(best,y+d)
        if j<n:
            t=order[j]
            w=rays[t]
            require(w%t.denominator==0)
            X+=w
            Y+=(w//t.denominator)*t.numerator
    return best


def prove(alpha,beta,X,caps,commands):
    slopes=beta if type(beta) is tuple else (-beta,beta)
    triangles=[triangle(alpha,s,X) for s in slopes]
    stream=iter(commands)
    count=0
    def subtree(box,path):
        nonlocal count
        op,*data=next(stream)
        if op=='A':
            for i,tr in enumerate(triangles):
                subtree(box,path+[(vector(data,tr),caps[i])])
        elif op in ('R','Q'):
            for b in branches(box,op,tuple(data)):
                subtree(b,path)
        else:
            require(op=='L')
            r,l,*weights=data
            raw=[]
            value=F(0)
            for i,w in weights:
                require(type(i) is int and 0<=i<len(path) and type(w) is int and w>0)
                v,c=path[i]
                value+=w*c
                raw.append((w,v))
            require(value>0)
            terms,B=integral(raw,value)
            u=chain(terms,B,1,box[:2],r)
            v=chain(terms,B,-1,box[2:],l)
            require(u+v>0,count,F(u+v,B))
            count+=1
    subtree((None,)*4,[])
    require(next(stream,None) is None)
    return count
