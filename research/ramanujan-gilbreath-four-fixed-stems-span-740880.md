# A more compact four-stem bank for all width-eight tiling primes

Keeping the [same four-stem format](https://github.com/eliottcassidy2000/math/blob/277b1dfe1751a4051238e69ec72b6b9836de8bbe/research/gilbreath-all-dyadic-tiling-primes-four-fixed-prefixes.md), the largest physical prefix span drops from **3,254,160 to 740,880**. Each chosen stem still has exact minimum full-continuation count (p−1)/8−1 at every designated tiling prime. No prime-dependent rescaling is needed. This is an improved explicit bank, not a proof of smallest possible four-stem span, and does not concern consecutive primes.

| Primitive C:K | Common scale | Physical span | Pair E_i,E_j | Exponents of 2,3,5,7 |
|---|---:|---:|---|---|
| 337:118 | 70 | 740880 | 8,4 | (0,1,−3,2) |
| 241:229 | 10 | 139320 | 8,3 | (−1,4,−1,−1) |
| 601:661 | 10 | 387000 | 8,3 | (−2,2,2,−2) |
| 101:86 | 70 | 378000 | 8,2 | (0,−1,2,−1) |

Use the backward distances E_i=8(C+5K)+iC+floor(i/2)K as before. The exponent row is for E_i/E_j, unchanged by scale. These stems come from solving two linear distance expressions against each other after fixing a ratio of 7-smooth numbers. Compare the named endpoint preservation in the [unit return clock atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/unit-return-clocks-fill-at-the-largest-circular-gap.md): here the useful sidecar is the ratio of two specific backward cells, not just the return length.

Write a,b,c,d for the dyadic logs of 2,3,5,7. The early shapes have (c−b,d−b)=(2a,3a) or (3a,2a), modulo the top split. The first stem covers the first early order, the last covers the second. In the late shape the logs b,c,d are j a,k a,l a modulo the lower two splits. At the top split, their remaining three bits are all 1. An exponent vector (u,v,w,z) therefore works when u+jv+kw+lz=0 and v+w+z is even, as in the [dyadic classification](https://github.com/eliottcassidy2000/math/blob/9b102b423b712675bef63a1335f8d0162dc15def/research/gilbreath-width-eight-two-dyadic-tiling-shapes.md) and the original four-stem bank. In the order (0,2,3),(0,3,2),(1,0,3),(1,3,0),(2,0,1),(2,1,0), use stems 1,3,2,2,3,4. All these assertions are direct checks of the four exponent vectors.

Except at 17, the selected stem has 17 distinct cells, a nonzero final full gap, and K invertible on its designated wheel. For primes beyond 38,700 this follows from the primitive spans, and for smaller tiling primes the replay checks it directly. (Physical scales have prime support only in {2,5,7}.) At 17 the first stem leaves six holes and one block with physical mark 1 modulo 17 fills them. For larger p, the wheel-tiling argument is unchanged: one prefix tile can be dropped, giving (p−1)/8−1 arms. One fewer arm requires the eight extra prefix cells to balance all three splits as singleton positions at the last split, contradicting the displayed collision. Any smaller arm count already fails cardinality.

All four actual stems have even gaps and satisfy C<3K, C≡K≠0 mod 3. At other primes p≠2,3 where K is invertible, park all third marks at zero by CRT. At primes dividing K the optional trace is independent of the letter, so the whole footprint has at most 25 cells and needs only the checks through 23 below. CRT keeps t≡2 mod 3 and permits t large enough for the strict second hit. This yields physical lifts and joint admissibility of every proper subfamily, not just separate witnesses on the target prime.

## Replay

The test for the finitely many small target wheels uses the early/late classifier from the original bank; the global certificates are the exponent rows above. The p=17 replay uses backward addresses, so its backward mark 16 corresponds to forward mark 1.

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


const W=[[337,118,70,5],[241,229,10,48],[601,661,10,72],[101,86,70,130]];
const G=[[0,2,3],[0,3,2],[1,0,3],[1,3,0],[2,0,1],[2,1,0]];
function addr([C,K,S]){const F=C+5*K;return [0,...Array.from({length:8},(_,i)=>(i+1)*F*S),...Array.from({length:8},(_,i)=>(8*F+(i+1)*C+Math.floor((i+1)/2)*K)*S)];}
let fail=[],special=[],n=0;
for(let p=17;p<=38700;p+=8)if(prime(p)){
 const D=data(p);if(!D)continue;const R=kind(D.e,D.h);if(!R)continue;n++;
 const [a,b,c,d]=[D.e[1],D.e[2],D.e[4],D.e[6]],W0=2**(R.levels[R.kind==="early"?2:1]);
 const mm=x=>(x%W0+W0)%W0;
 const sel=R.kind==="early" ? (mm(c-b)===mm(2*a)?1:2) :1<<(2+G.findIndex(A=>A.every((j,k)=>mm(j*a)===mm([b,c,d][k]))));
 const B=W.filter(x=>x[3]&sel);
 const ok=B.some(x=>{const Q=new Set(addr(x).map(v=>v%p));const unit=x[1]*x[2]%p!==0&&(x[0]+5*x[1])*x[2]%p!==0;return unit&&Q.size===17;});
 if(!ok){fail.push([p,sel,B.map(x=>[x.slice(0,3),new Set(addr(x).map(v=>v%p)).size,x[1]*x[2]%p,(x[0]+5*x[1])*x[2]%p])]);}
}
const [X]=W;const P=addr(X);
const one=Array.from({length:17},(_,a)=>a).filter(a=>new Set([...P,...Array.from({length:8},(_,i)=>(i+1)*a)].map(x=>x%17)).size===17); 
for(const x of W) {
 const A=addr(x), [C,K,S]=x;
 for(let p=2;p<=23;p++)if(prime(p)){
  const Q=A.slice();if((K*S)%p===0)for(let j=1;j<=8;j++)Q.push(j*C*S);
  if(new Set(Q.map(v=>v%p)).size===p)throw Error([x,p]);
 }
}
if(n!==10||fail.length!==1||fail[0][0]!==17||one.join()!=="16")throw Error([n,fail,one]);

```
