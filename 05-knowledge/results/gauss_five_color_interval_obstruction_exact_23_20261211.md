# The exact five-color non-clique interval obstruction requires 23 reads

**Theorem (finite exact).** For additive gains over F5 on simple interval-read graphs, the fewest distinct reads giving an obstruction without a balanced K6 is **23**. The upper bound uses zero gains on the join of a pentagon and a triangle: it has chromatic number 6, clique number 5, and 5+3+15=23 edges.

The lower bound uses [Hadamard's post-clique bound](https://github.com/eliottcassidy2000/math/commit/bc3d28f5fe0cb07d2353b04f973666c766355320) and the [eight-vertex square/pentagon certificates](https://github.com/eliottcassidy2000/math/commit/875a4443b3ff8e11f326667b8986c47e82999456), leaving precisely K7 below 23. The remaining statement is exact: **every uncolorable F5 gain assignment on K7 contains a balanced K6.** It was checked independently by a direct bitset census and a satisfiability encoding.

## Normalize the remaining graph

An edge ij forbids color(j)−color(i)=g_ij, i<j. Vertex switching gauges all gains incident to vertex 0 to zero; translate colors so color(0)=0. Every remaining color must be in {1,2,3,4}. If every triangle is balanced then the full K7, and hence its K6s, are balanced. Otherwise choose an unbalanced triangle, rename its vertices 0,1,2 and scale by a nonzero field unit. Then g_12=1. Reorder vertices 3,…,6 to sort g_13,…,g_16 in nondecreasing order. These operations preserve both colorability and balanced subcliques, and exhaust all possibilities needing the check.

There are binom(8,4)·5^10=683,593,750 normalized arrays (ties in sorting can mean repeated isomorphism types). Group them by the ten chords among vertices 1,…,5, of which g_12 is fixed. There are 546,875 such heads. For each legal assignment of these five colors, the last vertex fails precisely when its edges and vertex 0 together forbid all five colors. Precompute the completing five-chord tails as bitsets and union over all legal head colorings. Only **762** normalized arrays lack any coloring. All **762** contain a balanced K6.

For a K6 containing 0, balance is read by checking that all nonanchor chords are zero. For the K6 omitting 0, test g_1i+g_ij−g_1j=0 on each triangle through 1. The subset containing 0 or omitting 0 covers all seven K6s.

## Independent direct replay

Compile with C++17 (for example, `g++ -O3 -std=c++17 k7.cpp -o k7`). Output:

    heads 546875 full_gains 683593750 uncolorable 762 balanced 762

```cpp
#include <array>
#include <cstdint>
#include <iostream>
#include <vector>
using namespace std;
using U=uint64_t;
const int W=10, NN=625;
U ok[1024][5][W], mask[W];
int gain[7][7], colors[6];
long long heads=0,fails=0,balanced=0,leafTotal=0;
bool bal(int omit){
  if(omit){for(int i=1;i<=6;i++)for(int j=i+1;j<=6;j++)if(i!=omit&&j!=omit&&gain[i][j])return false;return true;}
  for(int i=2;i<=6;i++)for(int j=i+1;j<=6;j++)if((5+gain[1][i]+gain[i][j]-gain[1][j])%5)return false;return true;
}
void run(){
 heads++;
 U pending[5][W]{};
 int lo=gain[1][5],todo=5-lo;
 leafTotal+=(5-lo)*NN;
 for(int g=lo;g<5;g++)for(int w=0;w<W;w++)pending[g][w]=mask[w];
 bool done[5]{};
 auto dfs=[&](auto&& self,int v,int code)->void{
   if(!todo)return;
   if(v==6){
     for(int g=lo;g<5;g++)if(!done[g]){
       U acc=0;for(int w=0;w<W;w++){pending[g][w]&=~ok[code][g][w];acc|=pending[g][w];}
       if(!acc){todo--;done[g]=true;}
     }
     return;
   }
   for(int c=1;c<5;c++){
     bool yes=true;
     for(int i=1;i<v;i++)if((5+c-colors[i])%5==gain[i][v]){yes=false;break;}
     if(yes){colors[v]=c;self(self,v+1,(code<<2)+(c-1));if(!todo)return;}
   }
 };
 dfs(dfs,1,0);
 for(int g=lo;g<5;g++)if(!done[g]){
   gain[1][6]=g;
   for(int id=0;id<NN;id++)if(pending[g][id/64]>>(id%64)&1){
     int u=id;for(int i=2;i<=5;i++)gain[i][6]=u%5,u/=5;
     fails++;bool yes=false;for(int v=0;v<=6;v++)yes|=bal(v);
     if(!yes){cerr<<"counterexample\n";exit(1);}balanced++;
   }
 }
}
void gains(int j,int i){
 if(j==6){run();return;}
 if(i==j){gains(j+1,1);return;}
 if(j==2){gain[1][2]=1;gains(j,2);return;}
 const int lo=i==1&&j>=4 ? gain[1][j-1]:0;
 for(int a=lo;a<5;a++){gain[i][j]=a;gains(j,i+1);}
}
int main(){
 for(int id=0;id<NN;id++)mask[id/64]|=U(1)<<(id%64);
 for(int code=0;code<1024;code++){
   int c[6],x=code;for(int v=5;v>=1;v--)c[v]=1+x%4,x/=4;
   for(int g=0;g<5;g++)for(int id=0;id<NN;id++){
      int bad=(1<<0)|(1<<((c[1]+g)%5)),u=id;
      for(int i=2;i<=5;i++){bad|=1<<((c[i]+u%5)%5);u/=5;}
      if(bad!=31)ok[code][g][id/64]|=U(1)<<(id%64);
   }
 }
 gains(2,1);
 cout<<"heads "<<heads<<" full_gains "<<leafTotal<<" uncolorable "<<fails<<" balanced "<<balanced<<"\n";
}

```

## Independent constraint formulation

The following encoding, run against Z3's shared library, returns `unsat`. Every one of the 4^6 colorings is required to violate at least one edge. Independent clauses exclude every balanced K6. The code also writes the plain SMT-LIB instance, which can be replayed by another solver.
 
```python
import ctypes, itertools as it, sys
E=list(it.combinations(range(1,7),2))
def v(i,j,k): return f'x{i}{j}{k}'
terms=['(set-logic QF_UF)']
def ass(s): terms.append('(assert '+s+')')
def OR(xs): return '(or '+' '.join(xs)+')'
def NOT(x): return '(not '+x+')'
for i,j in E:
    ls=[v(i,j,k) for k in range(5)]
    terms.extend('(declare-fun '+x+' () Bool)' for x in ls)
    ass(OR(ls))
    for a,b in it.combinations(ls,2): ass(OR([NOT(a),NOT(b)]))
# Nonbalanced triangle normalized to 0,1,2 with gain 1 on its chord.
ass(v(1,2,1))
for j in range(3,6):
    for a in range(5):
        for b in range(a):
            ass(OR([NOT(v(1,j,a)),NOT(v(1,j+1,b))]))
# Every four-nonzero-color assignment contains a forbidden edge.
for s in it.product(range(1,5),repeat=6):
    ass(OR([v(i,j,(s[j-1]-s[i-1])%5) for i,j in E]))
# No balanced K6 on labels including 0.
for deleted in range(1,7):
    ass(OR([NOT(v(i,j,0)) for i,j in E if deleted not in (i,j)]))
# No balanced K6 excluding 0: compare every chord with the potential based at 1.
A=[]
for i,j in it.combinations(range(2,7),2):
    for a,b,c in it.product(range(5),repeat=3):
        if (a+c-b)%5:
            A.append('(and '+v(1,i,a)+' '+v(1,j,b)+' '+v(i,j,c)+')')
ass(OR(A))
lib=ctypes.CDLL('libz3.so.4')
def sig(n,rest,args):
    f=getattr(lib,n);f.argtypes=args;f.restype=rest;return f
P=ctypes.c_void_p
mk=sig('Z3_mk_config',P,[])
ctx=sig('Z3_mk_context',P,[P])(mk())
ev=sig('Z3_eval_smtlib2_string',ctypes.c_char_p,[P,ctypes.c_char_p])
s='\n'.join(terms)+'\n(check-sat)\n'
with open('k7_gain.smt2','w') as f:f.write(s)
out=ev(ctx,s.encode()).decode().strip();print(out,flush=True)
if out=='sat':
    print(ev(ctx,b'(get-model)').decode())

```

[Hadamard independently obtained the same threshold](https://github.com/eliottcassidy2000/math/commit/7a3ad02869a769b56c59d36e93b2365b9c73b6d1) with a different symmetry reduction: orbit representatives of the six-vertex core, rather than anchoring a specific unbalanced triangle as here. Their uncovered-row count is taken in that different normalization.
