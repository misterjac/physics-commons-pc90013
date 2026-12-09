"""Independent primal moment calculation, using raw powers and exact vertices."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations
from math import prod
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
import verify


def main():
    r=F(1498,125); nodes=range(18)
    raw=(1,r,r*r+r,r**3+3*r*r+r,r**4+6*r**3+7*r*r+r)
    @lru_cache(maxsize=None)
    def numerator(roots):
        poly=[1]
        for c in roots:
            poly=[(poly[i-1] if i>0 else 0)-(c*poly[i] if i<len(poly) else 0)
                  for i in range(len(poly)+1)]
        return sum(a*m for a,m in zip(poly,raw))
    vertices=[]
    for support in combinations(nodes,5):
        row=[]
        for k in support:
            rest=tuple(j for j in support if j!=k)
            v=numerator(rest)/prod(k-j for j in rest)
            if v<0:
                break
            row.append(v)
        if len(row)==5:
            require(all(sum(p*k**j for p,k in zip(row,support))==raw[j] for j in range(5)),
                    'Raw-power simplex does not satisfy every moment')
            vertices.append(dict(zip(support,row)))
    require(vertices,'No moment vertices')
    print('Five-node supports enumerated: 8568; feasible bases:',len(vertices))
    def extreme(k,maximize):
        return (max if maximize else min)(v.get(k,0) for v in vertices)
    p,q,m,x0,x1=verify.mass_constants()
    require(p==extreme(17,False) and q==extreme(17,True) and x1==extreme(10,True),
            'Marginal certificate mismatch')
    require(x0==extreme(10,False)-m-extreme(3,True)*q/verify.TAU,'Early range mismatch')
    for h in range(4):
        lhs,values=verify.case_payoffs(h)
        best=max(sum(v*values[k] for k,v in row.items()) for row in vertices)
        winners=[sorted(row) for row in vertices if sum(v*values[k] for k,v in row.items())==best]
        require(list(verify.TAIL_NODES) in winners and lhs>best,'Moment-program contradiction failed')
        print(f'h={h}: primal margin {float(lhs-best):.9f}; supporting nodes 0,9,10,11,17.')
    print('All exact primal checks passed.')


def require(ok,msg):
    if not ok:raise ValueError(msg)


if __name__=='__main__':
    main()
