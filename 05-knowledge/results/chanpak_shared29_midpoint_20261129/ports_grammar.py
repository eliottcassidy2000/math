"""Exact prescribed-midpoint decision for an infinite finite-alphabet receiver grammar."""
from collections import Counter,defaultdict
from functools import lru_cache
from ports import PERFECT,bank,g,possible_inputs


def smooth(letters, limit):
    out={1}
    for h in sorted(letters):
        vals=set()
        for j in out:
            while j<=limit:
                vals.add(j)
                j*=h
        out=vals
    return sorted(out)


def inverse(profiles, possible_heights):
    by_tq=defaultdict(list)
    possible_t=defaultdict(set)
    for hs, rows in profiles.items():
        for _,f,p,q,s,t,k in rows:
            by_tq[hs,t].append((f,p,q,s,k))
            possible_t[hs].add(t)
    @lru_cache(None)
    def starts(h):
        out={0,h}
        for hs,values in possible_t.items():
            if h%hs==0 and h//hs in possible_heights:
                out.update(t*(h//hs) for t in values)
        return out

    @lru_cache(50000)
    def fits(h,q,t,k):
        if k%2!=1 or k<max(1,h-t) or k>q+h-t: return False
        if q==0: return t==0 and k==h
        if h==1: return t==q%2 and k==g(q)
        bit=q%2
        if t==bit*h and q>=bit*h:
            r=(q-bit*h)//2
            for t2 in starts(h):
                k2=k-(1-bit)*(r+t2)
                if fits(h,r,t2,k2):return True
        for hs in profiles:
            if h%hs:continue
            j=h//hs
            if j not in possible_heights or t%j: continue
            for f,p,qs,s,ks in by_tq.get((hs,t//j),()):
                r=q-qs*j
                if r<0 or r%f:continue
                r//=f
                b=k-j*ks+h-p*r
                for t2 in starts(j):
                    k2=b-s*t2
                    if k2%hs==0 and fits(j,r,t2,k2//hs):return True
        return False
    return starts,fits


def test(letters, target=PERFECT):
    profiles=bank(letters)
    heights=smooth(letters,(target+385)//940)
    starts,fits=inverse(profiles,set(heights))
    surviving_heights=set()
    nrows=0
    hits=[]
    for h in heights:
        for e in (-1,1):
            for x,q,t,k in possible_inputs(h,e,target,starts):
                surviving_heights.add(h)
                nrows+=1
                if fits(h,q,t,k): hits.append((h,e,x,q,t,k))
    print('alphabet',sorted(letters),'height count',len(heights),
          'arithmetic survivor heights',len(surviving_heights),'rows',nrows,
          'accepted',hits, 'cache',fits.cache_info())
    return hits


if __name__=='__main__':
    assert test({5,17,29},157955734)
    assert test({5,17,29},157955850)
    assert not test({5,17,29})
    assert not test({5,9,13,17,29})
