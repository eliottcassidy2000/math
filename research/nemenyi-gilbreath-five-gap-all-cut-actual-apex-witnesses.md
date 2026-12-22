# Every cut is an actual apex collision on five consecutive-prime gaps

With trusted exact overall span and ordered prime residues mod 12, a fixed bank of physical interval sums of five consecutive half-gaps has **exactly** the same fault distance for recovering the apex as for recovering all five gaps. This claim is for every bank, not just for banks that attain a given minimum size.

Contract the two physical endpoints, keeping the two physical edges from an interior vertex to the contracted vertex distinct. Number interiors 1 through 4 and put the merged endpoint on side zero. Each nontrivial cut then has a unique mask m=1,…,15. The table supplies two actual consecutive-prime windows whose heights differ by a distinct constant on each of the two sides. They have the same trusted data and different apices. Their answers differ exactly on the edges crossing that cut. Thus minimum edge cut is an upper bound on opposite-apex distance. It is also a lower bound: for any difference of two prefix height vectors with the same span, any proper level set cuts only disagreeing edges. Constant differences mean identical half-gaps. The distance statement follows, and the exact condition for t lies and e erasures is min-cut≥2t+e+1.

The first, second, fourth, and eighth masks use [Fermat's singleton fixtures](https://github.com/eliottcassidy2000/math/blob/a1b72b5e719ab531e639ef21fc9b1084c4e2b3ab/research/fermat-gilbreath-actual-prime-eleven-gap-optimal-prism-bank.md), and mask 15 is the joint endpoint fixture independently found in several replays, including [Shannon's](https://github.com/eliottcassidy2000/math/blob/c7559b85941bc586d48b75bd24724a6ad8e0dd5a/research/shannon-gilbreath-span-known-prism-optimal-bank.md). The other ten masks isolate previously untested nonsingleton cuts in this model. This addresses the distinction between apex-only and full-height decoding raised by [Cauchy's tight-bank census](https://github.com/eliottcassidy2000/math/blob/a6f1e9c4b872ef9d305c57f4ed9d06db55dd0e14/research/cauchy-gilbreath-actual-prime-free-span-sharp-bank.md).

## Exact clean solution and complete census

Clean decoding therefore needs a connected graph. Four reads attain it and all clean optima are spanning trees of K₅ with its four edges incident to the merged endpoint doubled. There are **432** named trees: the reduced Laplacian is 6I−J of size four, with determinant 2·6³. Among maximum-length-one banks the full set of adjacent reads is a 5-cycle, so deleting one edge gives exactly five tight banks. No adjacent reads are needed instead if length two is allowed: the four length-two intervals form the path connecting the two parity rails at the fused endpoint.

|Required distance|Minimum reads|Named optimal banks, all lengths|Least width at optimum|Named optima at least width|
|--:|--:|--:|--:|--:|
|1|4|432|1|5|
|2|5|48|1|1|
|3|8|216|2|3|
|4|10|16|3|4|
|5|14|1|4|1|

The following independently trial-divides each window and tests all 16,384 named interval banks. At five gaps every physical length is available except the already trusted span. No analogous complete actual-cut certificate for eleven gaps is asserted.

```js
const W=[[1,109,4621,1,5],[2,2243,3011,2,0],[3,2549,4889,0,2],[4,1567,2239,0,2],[5,19163,27011,6,2],[6,3001,6793,1,3],[7,1583,4127,3,1],[8,5651,9431,2,0],[9,24527,39023,2,4],[10,13567,13999,0,2],[11,30389,41453,2,0],[12,101,857,4,0],[13,19163,21767,6,2],[14,3881,6029,1,3],[15,2789,4493,5,3]];
const primes=n=>{for(let i=2;i*i<=n;i++)if(n%i===0)return false;return n>=2;};
const window=s=>{let p=[];for(let k=s;p.length<6;k++)if(primes(k))p.push(k);if(p[0]!==s)throw Error("start");return p;};
const apex=p=>{let r=p.slice(1).map((v,i)=>(v-p[i])/2);while(r.length>1)r=r.slice(1).map((x,j)=>Math.abs(x-r[j]));return r[0];};
const bit=(m,i)=>i===0||i===5?0:m>>(i-1)&1;
const all=[];
for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)if(i||j!==5)all.push([i,j]);
for(const [m,x,y,a,b] of W){
 const P=window(x),Q=window(y);
 if(P.some((v,i)=>(v-Q[i])%12)||apex(P)!==a||apex(Q)!==b||a===b)throw Error("metadata");
 for(const [i,j] of [[0,5],...all])
  if((P[j]-P[i]!==Q[j]-Q[i])!==(bit(m,i)!==bit(m,j)))throw Error("cut");
}
const masks=Array.from({length:15},(_,m)=>all.reduce((n,[i,j],k)=>n|((bit(m+1,i)^bit(m+1,j))<<k),0));
function pop(x){let n=0;for(;x;x&=x-1)n++;return n;}
const best={};
for(let b=0;b<1<<all.length;b++){
 const h=Math.min(...masks.map(m=>pop(m&b))), k=pop(b);
 const w=Math.max(0,...all.map(([i,j],l)=>b>>l&1?j-i:0));
 for(let d=1;d<=h;d++){
   let o=best[d];
   if(!o||k<o.k){best[d]={k,N:1,w,W:1};continue;}
   if(k===o.k){o.N++;if(w<o.w){o.w=w;o.W=1;}else if(w===o.w)o.W++;}
 }
}
console.log(best);
```

## Archive transfers
- [Session 95 endpoint collision](https://github.com/eliottcassidy2000/math/blob/f24cff6e207952e0e4c664e7be54d98ed10e42a3/07-reflections/endpoint-sc-collision-s95.md): test the merged boundary via literal incidences; the contraction does not merge parallel physical reports.
- [Session 197 minimum-cover polynomial](https://github.com/eliottcassidy2000/math/blob/dba52210f48b7f0c4d85c6029a4b635ee8533ef5/session197/path-polynomials/MINIMUM_COVER_POLYNOMIAL.md): compute with the named support, not its scalar size; here that turns every geometric cut into a literal opposing-apex pair.
- [Session 241 two-burst inverse](https://github.com/eliottcassidy2000/math/blob/5bf3f7722a07f99b492de31115f275bcec95ccb0/01-canon/theorems/THM-5105-two-burst-shifted-product-inverse-and-exact-dyadic-coverage.md): a scalar is not intrinsically a full object read. Here the exhaustive separate cut witnesses establish the precise sense in which their fault distances nevertheless agree.

This is a finite, interior Gilbreath result.
