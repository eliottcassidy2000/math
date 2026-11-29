"""Endpoint-cover tables for all doubly pointed extensions of the shared edge."""
from collections import defaultdict
from pathlib import Path
import sys

RESULTS=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(RESULTS/'chanpak_movable_exact_windows_20261114'),
              str(RESULTS/'merged_metagraph_black_quotient_bridges_20261020')]
from census import tournament,schema
from replay_independent import attach,paths,profile


def all_contacts(A):
    n=len(A); full=(1<<n)-1
    end=paths(A); start=paths(tuple(full^r^(1<<i) for i,r in enumerate(A)))
    tab=[sum(row) for row in end]; tab[0]=1
    h,f=tab[-1],sum(x*tab[full^s] for s,x in enumerate(tab))
    p=[sum(row[i]*tab[full^s] for s,row in enumerate(start)) for i in range(n)]
    q=[sum(row[i]*tab[full^s] for s,row in enumerate(end)) for i in range(n)]
    cover=[[sum(end[s][i]*start[full^s][j] for s in range(full+1))
            for j in range(n)] for i in range(n)]
    for u in range(full+1):
        inside=[i for i in range(n) if u&(1<<i)]
        outside=[i for i in range(n) if not u&(1<<i)]
        P=sum(p[j] for j in inside); Q=sum(q[i] for i in outside)
        S=sum(end[-1][j] for j in inside); T=sum(start[-1][i] for i in outside)
        K=h-S+h-T+sum(cover[i][j] for i in outside for j in inside)
        yield (h,f,P,Q,S,T),K


def bank(mask):
    core=tournament(mask,6,schema(6)[0])
    out={}
    for u in range(64):
        base=attach(core,u,0,0,0,0)
        for v,row in enumerate(all_contacts(base)):
            out[u,v]=row
            if not u%19 and not v%31:
                assert row[0]+(row[1],)==profile(attach(base,v,0,0,0,0))
    return out


def collect():
    bank43,bank50,bank58=map(bank,(43,50,58))
    index=defaultdict(dict)
    for (u,v),(z,k) in bank43.items():
        index[z][k]=(u,v)
    collisions=defaultdict(list)
    for (u,v),(z,k) in bank50.items():
        for l,other in index[z].items():
            if k!=l:
                collisions[abs(k-l)].append((z,other,(u,v),l,k))
    print('different contact counts on opposite 29 extensions, absolute differences and row counts',
          sorted((d,len(entries)) for d,entries in collisions.items()))
    for d in sorted(collisions)[:2]:
        print('example',d,min(collisions[d]))
    same_arc=[]
    for uv,(z,k) in bank50.items():
        y,l=bank58[uv]
        if y==z and l!=k: same_arc.append((uv,z,k,l))
    print('same physical arc 50/58',len(same_arc),same_arc[:3])
    assert set(collisions)=={4} and len(collisions[4])==8 and not same_arc
    assert all(old[0] in (0,63) and new[0] in (0,63) for _,old,new,_,_ in collisions[4])
    return collisions


if __name__=='__main__':
    collect()
