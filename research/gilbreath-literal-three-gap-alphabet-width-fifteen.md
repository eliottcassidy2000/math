# Allowing prime gaps 2, 4 and 6 jumps the tested synchronization width from 2 to 15

For a continuation beginning at a prime >19, use only actual consecutive-prime gaps in {2,4,6}. Among such continuations ending at or below 10⁷, the largest width for **universal merger of parity-compatible cap-two incoming edges** is **15**. This is a finite census result. The preceding [two-gap obstruction](./gilbreath-fixed-two-gap-minimum-and-prime-alternation-barrier.md) allows only width 2 globally for gaps 2 and 4.

The attaining word is the consecutive-prime block

    23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89.

Its half-gap word is 313212331321323, and its moving boundary is

    3,2,0,1,0,1,0,0,0,0,1,0,0,0,1.

The early 3 and 2 are not replaced by parity bits; they are applied to every incoming height exactly. At width 16 the common binary prefix (1,0,1,1,0,1,1,0,0,0,0,0,1,0,1), followed by terminal 0 versus terminal 2, survives with distinct terminal heights 0 and 2. This explicitly witnesses the limit for the achieving word.

## Why the finite scan covers all eligible continuations

Sieve the primes through ten million and break the sequence at every gap >6. For each start, retain only its maximal allowed continuation. A common append cannot undo a merger, so if any shorter word synchronizes at a fixed width, its maximal extension does too. Deduplicate these suffix words, leaving 212 distinct candidates (not 212 occurrences). Terminal maps are causal in the incoming width: failure at width 16 also excludes every larger width. Among the 212 words the numbers passing widths 1 through 16 are respectively

    198,182,170,163,106,90,39,14,7,6,4,4,3,2,1,0.

## Exact column-history replay

For the entire continuation, compute the new-only boundary trace by taking the deepest entry after each append. Given the trace of the immediately preceding old-dependent column, an initial height x∈{0,1,2} determines the *whole* next trace by repeatedly taking its absolute difference with that preceding trace. The depth-first check shares a prefix's exact time trace among its three extensions. At each column, key the final height by the initial parity word up through that column; two heights in one bucket are exactly a merger failure. This checks arbitrary cap-two entrance heights, not merely binary predecessors or an entrance whose actual prime-2 history is known cold.

```js

function check(w,n){
 let e=[],b=[];for(let g of w){g=+g;const z=[g];for(const x of e)z.push(g=Math.abs(g-x));e=z;b.push(e.at(-1));}
 const T=b.length,W=[b],A=[];
 for(let i=0;i<n;i++){W.push(new Uint8Array(T));A.push(new Int8Array(1<<(i+1)).fill(-1));}
 function dfs(i,p){
  let d=W[i],z=W[i+1],m=A[i];
  for(let x=0;x<3;x++){let v=x;for(let t=0;t<T;t++)z[t]=(v=Math.abs(v-d[t]));
   let q=p|((x&1)<<i);if(m[q]>=0&&m[q]!==v)return false;m[q]=v;
   if(i+1<n&&!dfs(i+1,q))return false;
  }return true;
 }
 return dfs(0,0);
}

const N=1e7, a=new Uint8Array(N+1), p=[];for(let i=2;i<=N;i++)if(!a[i]){if(i>19)p.push(i);for(let j=i*i;j<=N;j+=i)a[j]=1;}
let st=0,W=new Map();for(let i=1;i<=p.length;i++)if(i===p.length||p[i]-p[i-1]>6){
 let w="";for(let j=i-1;j>st;j--){w=(p[j]-p[j-1])/2+w; if(!W.has(w))W.set(w,p[j-1]);}st=i;
}
let prev=Array.from(W.keys()),tab=[];
for(let n=1;n<=16;n++){prev=prev.filter(w=>check(w,n));tab.push([n,prev.length,...prev.sort((a,b)=>a.length-b.length||a.localeCompare(b)).slice(0,4).map(w=>[w,W.get(w)])]);if(!prev.length)break;}
const got=tab.map(x=>x[1]),want=[198,182,170,163,106,90,39,14,7,6,4,4,3,2,1,0];
if(String(got)!==String(want)||W.size!==212||String(tab[14][2])!=="313212331321323,23")throw Error(JSON.stringify(tab));
console.log(tab);

```

This tests a literal finite alphabet and finite range. Neither the width 15 control nor the failure at width 16 proves anything about the unrestricted leading-one conjecture.

## Global width-17 upper bound for the same literal alphabet

Every prime in an eligible continuation (all >19) is a unit modulo M=3·5·7·11·13=15015. Walk on the ordered reduced residues in the cyclic wheel, allowing forward jumps 2, 4, 6. Any prime word must appear among these paths. The longest chain of allowed consecutive wheel steps has 18 steps (replay below); skipping a residue cannot cross a larger forbidden gap or increase that chain's number of steps. In particular the wheel graph is acyclic. Reject any resulting offset list covering every residue modulo 17 or 19. No higher prime can have all residues covered by at most 19 offsets, and parity is already forced. There are 1,228 distinct words left. This arithmetic test is necessary for actual prime continuations, not sufficient for realization.

Every one of those words has a failure by width 18, with a **common binary feeder** followed by terminal 0 versus 2. The replay uses the exact column traces and emits a witness for each word; pairs are parity-compatible by construction. A failure extends to every wider edge by appending common coordinates on the right. Thus **globally**, for actual starting primes >19, the universal width lies in [15,17] under this alphabet. The finite optimum through ten million is 15 as above.

```js

const S=new Set(),M=15015,ps=[3,5,7,11,13],good=new Uint8Array(M);
for(let j=0;j<M;j++)good[j]=+ps.every(p=>j%p);
function dfs(r,w){if(w.length>18)throw Error("wheel exceeded 18");if(S.has(w+"@"+r))return;S.add(w+"@"+r);
 for(let g=1;g<=3;g++){let q=(r+2*g)%M;if(good[q])dfs(q,w+g);}
}
for(let r=0;r<M;r++)if(good[r])dfs(r,"");
const words=[...new Set([...S].map(x=>x.split("@")[0]))].filter(Boolean).filter(w=>{
 let z=[0];for(const g of w)z.push(z.at(-1)+2*+g);
 return [17,19].every(p=>new Set(z.map(x=>x%p)).size<p);
});


function witness(w,n){
 let e=[],b=[];for(let g of w){g=+g;const z=[g];for(const x of e)z.push(g=Math.abs(g-x));e=z;b.push(e.at(-1));}
 const T=b.length,W=[b,...Array.from({length:n},()=>new Uint8Array(T))],A=[];
 function dfs(i){
  const d=W[i],z=W[i+1];let u=0,v=2;
  for(let t=0;t<T;t++){u=Math.abs(u-d[t]);v=Math.abs(v-d[t]);z[t]=u;}
  if(u!==v)return A.slice(0,i);
  if(i+1===n)return null;
  A[i]=0;let q=dfs(i+1);if(q)return q;
  u=1;for(let t=0;t<T;t++)z[t]=(u=Math.abs(u-d[t]));
  A[i]=1;return dfs(i+1);
 }
 return dfs(0);
}

if(words.length!==1228||Math.max(...words.map(w=>w.length))!==18)throw Error("wheel");
for(const w of words){
 const v=witness(w,18);
 if(v===null)throw Error("not obstructed: "+w);
}
```

## Extending the finite optimum to 10⁸

Of the wheel candidates only 58 lack a common-binary-feeder failure witness by width 16, and **all 58 have length at least 16**. Only 16 lack such a witness by width 17. The odd-only sieve below finds no length-16 block above 19 and through 10⁸; hence the exact finite optimum remains 15 over this larger range. The wheel survivors are not claimed to work on every nonbinary entrance.

```js
// Continue directly after the wheel/witness replay.
const C=words.filter(w=>witness(w,16)===null);
if(C.length!==58||C.some(w=>w.length<16)||C.filter(w=>witness(w,17)===null).length!==16)
 throw Error("candidate count");

function scan(N,cands){
 const bad=new Uint8Array((N>>1)+1);
 for(let d=3;d*d<=N;d+=2)if(!bad[d>>1])for(let n=d*d;n<=N;n+=2*d)bad[n>>1]=1;
 const S=new Set(cands),lens=[...new Set(cands.map(w=>w.length))];let last=23,w="",ng=[],hits=[],long=0;
 for(let n=25;n<=N;n+=2)if(!bad[n>>1]){
  const g=(n-last)/2;
  if(g<=3){w+=g;ng.push(last);long=Math.max(long,w.length);
   for(const ell of lens)if(w.length>=ell){const z=w.slice(-ell);if(S.has(z))hits.push([z,ng.at(-ell),n]);}
  }else{w="";ng=[];}
  last=n;
 }
 return {hits,long,last};
}

const v=scan(100000000,C);
if(v.long!==15||v.hits.length!==0||v.last!==99999989)throw Error(JSON.stringify(v));
```

## A width-17 target, and no improvement through 10¹²

The 17-gap word `12123132123313332` has binary moving boundary `11000101000100001`. Its boundary at time 17 is 1. The [diagonal cap-two erasure](./erdos-gilbreath-diagonal-maxima-linear-synchronizer.md) therefore makes the entire width-17 strip binary, hence merges every same-parity pair. The offsets are

    0, 2, 6, 8, 12, 18, 20, 26, 30, 32, 36, 42, 48, 50, 56, 62, 68, 72.

Modulo 9,699,690 (the primorial through 19), the eight allowed start residues are 1,696,811; 3,048,161; 4,759,871; 5,600,711; 6,621,731; 7,312,421; 8,333,441; 9,684,791. In **each** phase every omitted even offset is divisible by a prime ≤19 after translation. Omitted odd positions are even. Thus no extra prime guards are required: every sufficiently large prime realization of this tuple would already be consecutive. The tuple is admissible: the eight phases cover the local tests through 19, and 18 positions cannot cover a larger prime. In particular the [Dickson prime-tuple conjecture](https://oeis.org/wiki/File:A_new_extension_of_Dirichlet%27s_theorem_on_prime_numbers.pdf) would make **17 the exact global width**. This is not a claim of a literal witness.

For an unconditional longer scan, use only the 58 words in C. Join the allowed residues by CRT through 19, skip candidates with any intended offset divisible by a prime from 23 through 997, and finish with trial division through √(10¹²). Skip starts ≤997 only because the preceding odd-only census already covered them. With endpoint ≤10¹² the CRT loops contain **109,075,672** (word,start) pairs. Just **43** pass all the small-prime filters and **none** are prime tuples, even before testing consecutiveness. Hence width **15** remains the exact maximum through **one trillion**. Finding even one sufficiently large simultaneous prime value in any of the eight phases of the named word would close the global gap.

```js
// Continue after the 58-candidate wheel filter C.

const primes=[2,3,5,7,11,13,17,19],M=primes.reduce((a,b)=>a*b);
function shape(w){let o=[0];for(const g of w)o.push(o.at(-1)+2*+g);return o}
function crt(o,ps){let R=[0],m=1;for(const p of ps){
 const seen=new Uint8Array(p);for(const z of o)seen[(p-z%p)%p]=1;
 let T=[];for(const x of R)for(let j=0;j<p;j++){let v=x+j*m;if(!seen[v%p])T.push(v);}
 R=T;m*=p;
 }return R;
}

function hunt(words,N){
 const B=Math.floor(Math.sqrt(N)),isComp=new Uint8Array(B+1),P=[];
 for(let p=2;p<=B;p++)if(!isComp[p]){P.push(p);for(let t=p*p;t<=B;t+=p)isComp[t]=1;}
 const small=P.filter(p=>p>=23&&p<=997);
 function prime(x){for(const p of P){if(p*p>x)return true;if(x%p===0)return x===p;}return true;}
 let starts=0,passes=0,tuples=[],hits=[];
 for(const w of words){
  const o=shape(w),end=o.at(-1);
  const F=small.map(p=>{const y=new Uint8Array(p);for(const z of o)y[(p-z%p)%p]=1;return [p,y];});
  for(const r of crt(o,primes)){
   const first=r>997?r:r+M;
   outer:for(let x=first;x+end<=N;x+=M){++starts;
    for(const [p,y] of F)if(y[x%p])continue outer;
    ++passes;
    if(o.every(z=>prime(x+z))){
     tuples.push([w,x,x+end]);
     const S=new Set(o);let ok=true;
     for(let z=2;z<end;z+=2)if(!S.has(z)&&prime(x+z)){ok=false;break;}
     if(ok)hits.push([w,x,x+end]);
    }
   }
  }
 }
 return {starts,passes,tuples,hits};
}

const w="12123132123313332", o=shape(w);
const residues=crt(o,primes).sort((a,b)=>a-b);
if(String(residues)!=="1696811,3048161,4759871,5600711,6621731,7312421,8333441,9684791")
 throw Error("phases");
for(const r of residues)for(let z=0;z<=72;z++)
 if(o.includes(z)===primes.some(p=>(r+z)%p===0))throw Error("guard");
const long=hunt(C,1000000000000);
if(long.starts!==109075672||long.passes!==43||long.tuples.length!==0||long.hits.length!==0)
 throw Error(JSON.stringify(long));
```
