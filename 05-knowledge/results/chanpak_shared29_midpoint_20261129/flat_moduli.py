"""Exact affine-word identities and a compact simultaneous-residue witness."""
from collections import deque
from fractions import Fraction
from functools import reduce

G = 59
SEED = (162,299,23)  # midpoint, split, end
TARGET = 2**60*(2**61-1)


def compose(left, right):
    """(a,d,c) sends (h,u) to (h+a*u+c,u+d)."""
    a,d,c = left
    b,e,f = right
    return a+b,d+e,c+f+a*e


def power(move, n):
    a,d,c = move
    return n*a,n*d,n*c + a*d*(n*(n-1)//2)


def identities():
    # Use G=1 symbolically since the vertical and constant entries are linear in G.
    A = [(2**j,-Fraction(1,2**(j+1)),0) for j in range(3)]
    comm = reduce(compose,[A[0],A[1],power(A[0],-1),power(A[1],-1)])
    rel = reduce(compose,[power(A[0],2),power(A[1],-5),power(A[2],2)])
    pure = compose(power(comm,-5),power(rel,-1))
    assert comm == (0,0,Fraction(3,4)) and rel == (0,0,-4) and pure == (0,0,Fraction(1,4))
    print('central translations per unit G:',comm[2],rel[2],pure[2])


def append_K(s):
    h,u,e=s
    return h+u-e,2*u-G,G


def spaced(s, ell):
    h,u,e=s
    assert ell>=1
    return append_K((h,u<<ell,0))


def binary_prefix(target, bits):
    s=append_K(SEED)
    chosen=[]
    for j in range(1,bits):
        if ((s[0]-target)>>j)&1:
            s=spaced(s,j)
            chosen.append(j)
    assert (s[0]-target) % (1<<bits) == 0
    return s,chosen


def odd_suffix(s, target, bits, m):
    # W_bits and W_(bits+1) already generate D and A modulo odd m.
    start = (s[0]%m,s[1]%m)
    before = {start:None}
    q = deque([start])
    while q:
        h,u = state = q.popleft()
        if h == target%m:
            suffix=[]
            while before[state] is not None:
                prev,ell = before[state]
                suffix.append(ell)
                state=prev
            return suffix[::-1]
        for ell in (bits,bits+1):
            t=(u*pow(2,ell,m))%m
            nxt=((h+t)%m,(2*t-G)%m)
            if nxt not in before:
                before[nxt] = state,ell
                q.append(nxt)
    raise ArithmeticError('target residue not found')


if __name__ == '__main__':
    identities()
    bits,odd = 121,3*11*59
    state,chosen=binary_prefix(TARGET,bits)
    suffix=odd_suffix(state,TARGET,bits,odd)
    for ell in suffix:
        state=spaced(state,ell)
    steps=1+sum(ell+1 for ell in chosen+suffix)
    assert (state[0]-TARGET) % ((1<<bits)*odd)==0
    print('binary P-run lengths before K:',chosen)
    print('odd suffix P-run lengths before K:',suffix)
    print('total appended sites',steps,'midpoint bit length',state[0].bit_length())
