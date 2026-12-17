#!/usr/bin/env python3
"""Exact finite checks for block extraction with a larger public code dimension.

Checks interpolation identities and boundary operators using rational arithmetic.
This is a verification of algebraic proof components, not the full reduction.
"""

from fractions import Fraction as F
from pathlib import Path
import json


def mul(a, b):
    out = [F(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i+j] += x*y
    return out


def add(a, b):
    out = [F(0)] * max(len(a), len(b))
    for i, x in enumerate(a):
        out[i] += x
    for i, x in enumerate(b):
        out[i] += x
    return out


def evaluate(poly, x):
    value = F(0)
    for c in reversed(poly):
        value = value*x+c
    return value


def qbinom(n, k, q):
    value = F(1)
    for i in range(k):
        value *= F(q**(n-i)-1, q**(k-i)-1)
    assert value.denominator == 1
    return value


def product(values):
    result = F(1)
    for value in values:
        result *= value
    return result


def interpolation(a, k, ell, q):
    h = ell-k
    poly, basis = [F(0)], [F(1)]
    for j in range(h):
        denominator = product(1-F(1, q**b) for b in range(k-a+2, k+j+2))
        coefficient = qbinom(j+a-1, a-1, q)/denominator
        poly = add(poly, [coefficient*x for x in basis])
        basis = mul(basis, [-F(1, q**(k+j+1)), F(1)])
    return poly


def chain_step(vector, q):
    result = [vector[0]]
    for d in range(1, len(vector)):
        hold = F(1, q**d)
        result.append(hold*vector[d]+(1-hold)*vector[d-1])
    return result


def apply_poly(poly, vector, q):
    current = vector
    result = [F(0)]*len(vector)
    for coefficient in poly:
        result = [x+coefficient*y for x,y in zip(result,current)]
        current = chain_step(current,q)
    return result


def main():
    cases = 0
    rank_one_cases = 0
    operator_cases = 0
    hitting_cases = 0
    examples = []
    for q in (2,3,4,5):
        for k in range(1,9):
            for ell in range(k+1,k+6):
                h = ell-k
                for a in range(1,k+1):
                    poly = interpolation(a,k,ell,q)
                    filt = product_poly = [F(1)]
                    for i in range(a):
                        filt = mul(filt,[F(1),-F(q**i)])
                    combined = mul(poly,filt)
                    for d in range(k+1,ell+1):
                        node = F(1,q**d)
                        assert evaluate(poly,node)*evaluate(filt,node)==1
                    for d in range(k+1,ell+1):
                        unit = [F(int(i==d)) for i in range(ell+1)]
                        assert apply_poly(combined,unit,q)==unit
                        operator_cases += 1
                    cases += 1
                    if a==1:
                        assert all(c>0 for c in poly)
                        z = sum(abs(c) for c in poly)
                        expected = sum(1/(1-F(1,q**d)) for d in range(k+1,ell+1))
                        assert z == expected
                        assert h < z <= h+F(2,3)
                        xi = sum(abs(c) for c in combined[h:])
                        expected_xi = 1/product(1-F(1,q**d) for d in range(k+1,ell+1))
                        assert xi == expected_xi
                        assert xi < 2
                        rank_one_cases += 1
                        if q==2 and k in (1,4,8) and h in (1,3,5):
                            examples.append({'q':q,'k':k,'ell':ell,'Z':str(z),'Xi':str(xi)})
                # Exact hitting probabilities and the Gaussian union bound.
                state = [F(int(d==ell)) for d in range(ell+1)]
                for time in range(1,h+5):
                    nxt = [F(0)]*(ell+1)
                    nxt[0] += state[0]
                    for d in range(1,ell+1):
                        hold=F(1,q**d)
                        nxt[d] += state[d]*hold
                        nxt[d-1] += state[d]*(1-hold)
                    state=nxt
                    if time>=h:
                        probability=sum(state[k+1:])
                        union=qbinom(ell,h-1,q)*F(1,q**(time*(k+1)))
                        assert probability<=union
                        hitting_cases+=1
    report={'status':'passed','scope':'Exact finite interpolation and Markov identities for partial equation extraction.',
            'interpolation_parameter_cases':cases,'operator_basis_checks':operator_cases,
            'rank_one_norm_checks':rank_one_cases,'hitting_probability_checks':hitting_cases,'examples':examples}
    destination=Path(__file__).with_suffix('.json')
    destination.write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps({k:v for k,v in report.items() if k!='examples'},indent=2))


if __name__=='__main__':
    main()
