# Width-eight multiplicative wheel tilings have two dyadic shapes

**Proved.** The [three-vanishing-level characterization](https://github.com/eliottcassidy2000/math/blob/1016206065fbb6a3594bc91590e5e0876d7e1612/research/gilbreath-full-continuations-multiplicative-tiling-exact-minimum-helly.md#exact-tiling-criterion-for-other-primes) for {1,…,8} reduces to a direct test on the four logarithms of **2,3,5,7**. Two consecutive levels are forced by the 1,2,4,8 subfamily; the third split occurs either before both or after both. In particular, not all tiling primes are eighth-power transversal primes. This classifies multiplicative tile shapes, not minimum cover sizes with arbitrary prefix.

Let p−1=2^h q with q odd and h≥3. Work with logs (a,b,c,d) of (2,3,5,7) modulo 2^h. Set r=v₂(a) (take r=h if a=0), H=2^r, and W=4H. The four power-of-two logs are U={0,a,2a,3a}; the other four are V={b,b+a,c,d}, as a labeled multiset. Then:

1. Require r+2≤h, that all four entries of V have the same residue modulo H, and that their four residues modulo W are distinct.
2. **Early:** if the common residue modulo H is nonzero, these conditions suffice. The levels are v₂(b)+1, r+1, r+2.
3. **Late:** if the common residue modulo H is zero, match v∈V to the unique u∈U congruent to v mod W. Require the four differences v−u to have the same finite valuation s<h. The levels are r+1,r+2,s+1.

No root-of-unity sweeps are needed after computing the logs in the dyadic subgroup.

## Why the quartet forces this dichotomy

At level j the logs form prefixes modulo 2^j. A vanishing level means each occupied prefix at level j−1 splits into both children with equal counts. A mask of eight points with three vanishing levels must double the number of occupied prefixes exactly three times and do nothing else: any extra split would give more than eight eventual occupied residues. Thus each other level has just one child at every occupied prefix. In particular the eight logs are distinct at the final depth. Conversely, exactly this full-level splitting pattern for eight distinct leaves gives three vanishing levels, since every child has the same number of descendant leaves.

The four powers-of-two logs already have pair differences of valuations r and r+1; that forces levels r+1 and r+2 and rules out r+2>h. If the third split is earlier, the four powers occupy one whole subbranch and the four other logs must occupy the other. This forces their common nonzero residue mod H and four distinct residues mod W. If the third split is later, all eight logs have the same residue mod H, and each power-of-two log must have a unique partner in its W-bucket. The same later split height must occur in all four buckets. The displayed tests recover exactly those alternatives.

## Census through ten million

| Shape | Levels | Number of primes | First example |
|---|---|---:|---:|
| early | 1,2,3 | 1344 | 17 |
| late | 2,3,4 | 54 | 48049 |
| early | 2,3,4 | 42 | 61441 |
| early | 1,3,4 | 79 | 144737 |
| early | 1,4,5 | 6 | 488417 |
| early | 2,4,5 | 3 | 1423969 |
| late | 2,3,5 | 3 | 1566049 |
| late | 3,4,5 | 2 | 1768321 |
| early | 3,4,5 | 1 | 3047041 |

The 190 nontransversal cases are precisely those outside the first row. For example 48049 needs a late split and 144737 skips level 2. A test of just the eighth-power quotient misses both. The replay checks the short criterion against the original character test at every candidate prime, rather than assuming the counts.

```js
function modpow(x,n,p){let r=1;while(n){if(n%2)r=r*x%p;x=x*x%p;n=Math.floor(n/2);}return r;}
function prime(p){for(let d=2;d*d<=p;d++)if(p%d===0)return false;return p>1;}
function data(p){
 let h=0,q=p-1;while(q%2===0){h++;q/=2;}if(h<3)return null;
 let g;for(g=2;modpow(g,(p-1)/2,p)!==p-1;g++);
 const root=modpow(g,q,p),D=new Map;let w=1;
 for(let i=0;i<(1<<h);i++){D.set(w,i);w=w*root%p;}
 const e=Array.from({length:8},(_,i)=>D.get(modpow(i+1,q,p)));
 const lev=[];
 for(let j=1;j<=h;j++){
  const m=1<<j,c=new Map;
  for(const x of e){const k=x%m;c.set(k,(c.get(k)??0)+1);}
  if([...c].every(([k,v])=>v===c.get(k^(m>>1))))lev.push(j);
 }
 return {p,e,h,lev};
}function kind(E,h){
 const M=2**h,v2=x=>{x=(x%M+M)%M;if(!x)return h;let j=0;while(x%2===0){j++;x/=2;}return j;};
 const [a,b,c,d]=[E[1],E[2],E[4],E[6]],r=v2(a);if(r+2>h)return null;
 const H=2**r,W=4*H,V=[b,(a+b)%M,c,d];
 if(new Set(V.map(x=>x%W)).size!==4)return null;
 if(!V.every(x=>x%H===b%H))return null;
 if(b%H)return {kind:"early",levels:[v2(b)+1,r+1,r+2]};
 const T=[0,a,2*a%M,3*a%M],q=V.map(x=>v2(x-T.find(t=>t%W===x%W)));
 if(!q.every(x=>x===q[0])||q[0]===h)return null;
 return {kind:"late",levels:[r+1,r+2,q[0]+1]};
}

const limit=10000000,S=new Uint8Array(limit+1),stat={},ex={};
for(let i=2;i*i<=limit;i++)if(!S[i])for(let j=i*i;j<=limit;j+=i)S[j]=1;
for(let p=17;p<=limit;p+=8)if(!S[p]){
 const D=data(p);const R=kind(D.e,D.h);
 if((R!==null)!==(D.lev.length===3)||R&&String(R.levels)!==String(D.lev))throw Error([p,D,R]);
 if(R){const k=R.kind+":"+R.levels.join(",");stat[k]=(stat[k]??0)+1;ex[k]??=p;}
}
const expect={"early:1,2,3":1344,"late:2,3,4":54,"early:2,3,4":42,"early:1,3,4":79,"early:1,4,5":6,"early:2,4,5":3,"late:2,3,5":3,"late:3,4,5":2,"early:3,4,5":1};
if(JSON.stringify(stat)!==JSON.stringify(expect))throw Error(stat);
console.log({stat,ex});
```
