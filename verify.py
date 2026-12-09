"""Exact finite certificate for the 17-stage, fourth-order SSP bound."""
from fractions import Fraction as F
from math import factorial


R = F(1498,125)             # 11.984
TAU = F(47,1000)
NODES = tuple(range(18))
TAIL_NODES = (0,9,10,11,17)


def require(ok, message):
    if not ok:
        raise ValueError(message)


def basis(k, support, x):
    result = F(1)
    for i in support:
        if i != k:
            result *= F(x-i,k-i)
    return result


def polynomial_mean(values):
    """Newton expansion on the length nodes, with E binom(K,j)=r^j/j!."""
    layer = list(map(F,values))
    total = F(0)
    for j in range(5):
        total += layer[0]*R**j/factorial(j)
        layer = [v-u for u,v in zip(layer,layer[1:])]
    require(not any(layer), 'Degree exceeds four')
    return total


def atom(k, support, sign):
    vals = [basis(k,support,j) for j in NODES]
    require(all(sign*(v-(j==k)) >= 0 for j,v in zip(NODES,vals)),
            'Cardinal polynomial fails to bound the indicator')
    return polynomial_mean(vals)


def mass_constants():
    # The signs select exact polynomial minorants and majorants.
    p, q = atom(17,(0,9,10,16,17),-1), atom(17,(0,1,10,11,17),1)
    low10 = atom(10,TAIL_NODES,-1)
    high10 = atom(10,(0,1,10,16,17),1)
    high3 = atom(3,(0,3,10,11,17),1)
    h = [k*(17-k)*(k-10)*(k-9) for k in NODES]
    require(min(h)>=0, 'Nonnegative moment weight required')
    d = min(h[17-i]*h[10+i] for i in range(1,7))
    require(d==88704 and 0<p<q<1, 'Invalid prefix constants')
    m = polynomial_mean(h)**2/(d*p)
    x0 = low10-m-high3*q/TAU
    x1 = high10
    require(0<x0<x1<1, 'Invalid bounds on undecided length-ten mass')
    return p,q,m,x0,x1


def early_coefficients():
    p,q,m,x0,x1 = mass_constants()
    def f(prob,x):
        return 49*prob*x/(prob+x)
    a = (f(p,x1)-f(p,x0))/(x1-x0)
    b = (f(q,x0)-f(p,x0))/(q-p)
    constant = f(p,x0)-a*(m+x0)-b*p
    require(min(a,b)>0, 'Positive slopes required')
    return constant,a,b,-a*q/TAU


def tail_payoffs(h):
    values=[F(0) for _ in NODES]
    error=F(0)
    for t in range(h+8,18):
        w=t-h-4
        z=F(15) if t<=9 else (F(31,2) if t==10 else (F(33,2) if t==11 else F(17)))
        for k in range(t,18):
            loss=(k-z)**2
            if t<=10 and k!=17:
                loss=0 if k==10 else max(loss,(k-10)**2)
            values[k]+=w*loss
        if t<=10:
            error+=TAU*w*(10-z)**2
    return values,error


def case_payoffs(h):
    tail,extra=tail_payoffs(h)
    const,a,b,c = early_coefficients()
    d=F(h*(h+7),2)
    values=[v+extra-d*(const+a*(k==10)+b*(k==17)+c*(k==3))
            for k,v in zip(NODES,tail)]
    lhs=R**3/6-(h+3)*R**2/2
    return lhs,values


def main():
    print('Exact exclusion radius',R,'=',float(R),'and prefix threshold',TAU)
    for h in range(4):
        lhs,values=case_payoffs(h)
        majorant=[sum(values[k]*basis(k,TAIL_NODES,j) for k in TAIL_NODES)
                  for j in NODES]
        require(all(v>=b for v,b in zip(majorant,values)),
                'Tail polynomial fails to majorize the payoff')
        gap=lhs-polynomial_mean(majorant)
        require(gap>0,'Missing strict separation')
        print(f'h={h}: all 18 nodes covered; strict contradiction margin > '
              f'{int(gap*10**6)}/1000000')
    print('No 17-stage order-four tableau is feasible at the stated radius.')


if __name__=='__main__':
    main()
