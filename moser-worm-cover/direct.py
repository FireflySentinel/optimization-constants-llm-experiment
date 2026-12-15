"""Exact geometry and proof interpreter for an orientation-preserving worm cover."""
from fractions import Fraction as F
from bisect import bisect_left
from math import lcm


def require(test, *info):
    if not test:
        raise ValueError(info)


def order_key(x, y):
    """Order from immediately after the downward vertical around to itself."""
    if x:
        return (0 if x > 0 else 2, F(y, x))
    require(y)
    return (1 if y > 0 else 3, 0)


class Fan:
    def __init__(self, directions):
        self.d = directions
        for x,y,r in self.d:
            require(r>0 and x*x+y*y == r*r)
        require(all(x==0 and (y==r if i==2 else y==-r)
                    for i,(x,y,r) in enumerate(self.d[:3])))
        self.nr = sum(x>0 for x,y,r in self.d)
        self.nl = len(self.d)-self.nr-3
        self.R = range(3,3+self.nr)
        self.L = range(3+self.nr,len(self.d))
        self.order = [*self.R,2,*self.L,1]
        self.keys = [order_key(*self.d[i][:2]) for i in self.order]
        require(all(a<b for a,b in zip(self.keys,self.keys[1:])))
        require(self.nl>0 and self.nr>0)

    def split(self, x, y):
        """Resolve a vector into positive multiples of at most two consecutive rays."""
        key=order_key(x,y)
        k=bisect_left(self.keys,key)
        i,j=self.order[k-1],self.order[k]
        if self.keys[k]==key:
            return [(j,x,y)]
        a,b,_=self.d[i]
        c,d,_=self.d[j]
        det=a*d-b*c
        require(det>0)
        u=F(d*x-c*y,det)
        v=F(a*y-b*x,det)
        require(u>0 and v>0)
        return [(i,a*u,b*u),(j,c*v,d*v)]

    def support(self, i, j):
        require(0<=i<len(self.d) and 0<=j<len(self.d))
        x,y,d=self.d[i]
        return [(i,F(x,d),F(y,d)),(j,F(-x,d),F(-y,d))]

    def pieces(self, angle, normals):
        a,c,d=angle
        require(d>0 and a*a+c*c==d*d)
        return [self.split(F(a*x-c*y,d),F(c*x+a*y,d)) for x,y in normals]

    def bound_squared(self, f, box):
        """The four types of partial sums, with integer arithmetic."""
        p,P,q,Q=box
        def sums(side):
            out=[(0,0)]
            for i in side:
                x,y=out[-1]
                a,b=f.get(i,(0,0))
                out.append((x+a,y+b))
            return out
        def diameter(s):
            return max((a-x)**2+(b-y)**2 for x,y in s for a,b in s)
        U,V=sums(self.L),sums(self.R)
        x,y=f.get(0,(0,0))
        x,y=x+U[-1][0],y+U[-1][1]
        r,s=f.get(1,(0,0))
        return max(diameter(set(U[q:])),diameter(set(V[:P+1])),
                   max((x-a)**2+(y-b)**2 for a,b in U[:Q+1]),
                   max((r+a)**2+(s+b)**2 for a,b in V[p:]))


def triangle(alpha, slope, X):
    require(X>0 and -alpha<slope<alpha)
    u=(1+slope/alpha)/(2*X)
    v=(1-slope/alpha)/(2*X)
    return [(-u,-alpha*u),(-v,alpha*v),(1/X,slope/X)]


def integer_form(weighted, value):
    """Clear one common denominator in a leaf."""
    d=lcm(value.denominator,*(z.denominator for w,row in weighted
                              for i,x,y in row for z in (x,y)))
    f={}
    for w,row in weighted:
        require(type(w) is int and w>0)
        for i,x,y in row:
            a,b=f.get(i,(0,0))
            f[i]=(a+x.numerator*(d//x.denominator)*w,
                  b+y.numerator*(d//y.denominator)*w)
    require(sum(x for x,y in f.values())==sum(y for x,y in f.values())==0)
    return f,value.numerator*(d//value.denominator)


def prove(fan, triangles, caps, commands, angular=None):
    """Verify the tree. Optionally emit the angular proof from the same data."""
    stream=iter(commands)
    def subtree(box, path):
        op,*data=next(stream)
        if op=='A':
            if angular is not None:
                angular.append((op,*data))
            rows=[sum(fan.pieces(data,tr),[]) for tr in triangles]
            return sum(subtree(box,path+[(rows[j],caps[j])]) for j in range(2))
        if op in ('R','Q'):
            k,=data
            i=0 if op=='R' else 2
            require(type(k) is int and box[i]<=k<box[i+1])
            if angular is not None:
                side=fan.R if op=='R' else fan.L
                x,y,d=fan.d[side[k]]
                angular.append((op,abs(x),y,d))
            a=box[:i+1]+(k,)+box[i+2:]
            b=box[:i]+(k+1,)+box[i+1:]
            return subtree(a,path)+subtree(b,path)
        require(op=='L')
        weighted=[]
        B=F(0)
        for term in data:
            if len(term)==2:
                j,w=term
                require(0<=j<len(path))
                row,cap=path[j]
                B+=cap*w
            else:
                i,j,w=term
                row=fan.support(i,j)
            weighted.append((w,row))
        require(B>0)
        f,Y=integer_form(weighted,B)
        require(fan.bound_squared(f,box)<Y*Y,box)
        if angular is not None:
            # The old abscissas only choose widths. The new proof verifies
            # the actual rotated normals without using any support rows.
            def width(side,m,sign):
                x=0
                largest=0
                for i in side[:m]:
                    x+=sign*f.get(i,(0,0))[0]
                    largest=max(x,largest)
                return (largest,Y)
            _,P,q,_=box
            right=width(fan.R,P,1)
            left=width(fan.L[::-1],fan.nl-q,-1)
            angular.append(('L',right,left,*(t for t in data if len(t)==2)))
        return 1
    n=subtree((0,fan.nr,0,fan.nl),[])
    require(next(stream,None) is None)
    return n
