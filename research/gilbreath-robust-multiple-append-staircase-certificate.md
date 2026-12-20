# A staircase certificate for all bounded continuations, not just the actual next prime

The [one-gap leading-one criterion](https://github.com/eliottcassidy2000/math/commit/eedfb1f5a9f3944d1b895cb2cea24b24f0346d8a) tests the next half-gap against the marked right edge. The [genuine-fold ledger](https://github.com/eliottcassidy2000/math/commit/61de2b6fff7dd5b64eeb3865ae8df40786c06e96) separates the nonbinary prefix from a binary tail. This note proves a stronger finite target: one fixed prime-prefix staircase can certify every bounded continuation of a given length, without knowing the new gap sizes or even their parities. It also certifies no holes at the intermediate edges.

Use the normalized right diagonal a=(a_0,...,a_(L-1)) on the odd-prime half-gaps. Appending a half-gap x gives b_0=x and b_(i+1)=|b_i-a_i|. The last b_L<=1 is exactly the original new leading value |2b_L-1|=1, provided earlier leading values were correct. The last position is not frozen in the subsequent update. Only the first L sites are used as the fixed comparison register.

**Theorem.** Fix a cap H on every future appended half-gap, and B=max(H,max a_i). Let j_0 be beyond the last original nonbinary driver. On bits on the original L sites let P be exclusive prefix XOR. For t>=0 put v_t=P^t(a mod 2). Choose disjoint consecutive bands [j_t,j_(t+1)) inside [j_0,L) for t=0,...,K-1. For t=0 require at least B ones in v_0 on the band. For t>=1 let w_t be the least power of two >=t; in each residue class modulo w_t count the zeros and the ones of v_t on that band. Require the sum of the *smaller* counts across those classes to be at least B. Then **every one of the H^K sequences of positive half-gaps bounded by H has leading value 1 at every one of its K new appends**. Each edge immediately before one of those appends has no interior holes in its safe-next-gap set.

Proof: After t appends the exact parity row on the original L sites is v_t plus a linear combination of the columns binomial(i,k) mod 2, 0<=k<t. Indeed the update is a P application followed by a constant bit, and P^k of the all-ones row is the binomial column by summation. Those columns are periodic mod w_t by Lucas's rule, since k<w_t. Even allowing arbitrary bit flips independently by residue class, the number of ones on the band is at least the sum of minority counts. Inductively the old edge is binary from j_t to its actual end. All values anywhere are <=B, since every update is an absolute difference of two values in [0,B]. Enter the chosen band with b_(j_t)<=B: while this feed is above 1, each old one subtracts one, and each zero leaves it unchanged. The B ones force the feed into {0,1} no later than j_(t+1). It remains binary up to the new apex, and the inductive claim follows. Before the append, each nonbinary driver is left of this band and sees a suffix sum >=B; binary drivers never dominate 1 plus their suffix sum. Thus the archived single-gap criterion gives no holes. B-1 ones would suffice for contraction alone (unless B=0 trivially), but B keeps the no-hole certificate without an extra case.

**Finite prime-prefix receipts.** The listed anchors use actual consecutive odd primes through the stated endpoint. For each anchor, the bands are chosen by taking the first endpoint where the minority-count threshold is reached. Therefore the hypothetical continuations are simultaneous over every possible choice of future half-gaps, not a sieve experiment or a claim that the actual prime gaps obey the cap indefinitely.

| Last prime | Original binary start j_0 | H | Certified number of arbitrary appends |
|---:|---:|---:|---:|
| 997 | 8 | 16 | 4 |
| 9,973 | 7 | 32 | 14 |
| 49,999 | 9 | 64 | 29 |
| 99,991 | 8 | 32 | 75 |
| 99,991 | 8 | 64 | 50 |
| 99,991 | 8 | 128 | 30 |

At 99,991 with H=64, the first bands start at 8,145,276,417,564,706 and the last boundary leaves 155 original positions unused. A separate direct tree expanded 34,716 appends across 700 synthetic initial diagonals with H=3 and horizons truncated at 4; all certified apices were binary.

**Three archive transfers.** The [Shiu annulus certificate](https://github.com/eliottcassidy2000/math/commit/7423efa7834a4d16c5e5e8abf2d62e252cb0a165) uses actual marked dyadic support rather than repeated congruence alone. [The Collatz cylinder packing](https://github.com/eliottcassidy2000/math/blob/d90339b608ab80b357a72cd779056c63fe4d338b/research/collatz-mechanical-cylinder-capacity-lift-fence.md) motivates spending each band just once. [The BSD two-register law](https://github.com/eliottcassidy2000/math/blob/f61889b33beb673a8cd72dfc60579f0ad6fa275e/research/bsd-ordinary-jet-two-register-precision-law.md) similarly forces separation between the low read and the exceptional integer debt. Here the actual stronger target is a worst-case parity bank with integer propagation; the limitation is that a finite original edge gives only finitely many disjoint bands. No uniform renewal or all-prime gap-cap comparison follows.

## Replay

```js
function primes(n){const S=new Uint8Array(n+1),P=[];for(let p=2;p<=n;p++)if(!S[p]){P.push(p);for(let j=p*p;j<=n;j+=p)S[j]=1;}return P;}
function diagonal(N){
 const P=primes(N).slice(1),A=new Uint16Array(P.length-1);let H=0;
 for(let j=1;j<P.length;j++){let x=(P[j]-P[j-1])/2;
  for(let i=0;i<j-1;i++){const z=A[i];A[i]=x;x=Math.abs(x-z);}A[j-1]=x;
  if(x>1)throw Error('apex');
 }return [P.at(-1),A];
}
function cert(A,H){
 const B=Math.max(H,...A),L=A.length;let j0=0,last=0,V=Uint8Array.from(A,a=>a&1),bands=[];
 for(let i=0;i<L;i++)if(A[i]>1)j0=i+1;last=j0;
 for(let t=0;;t++){
  let w=1;while(w<t)w*=2;const mask=w-1,a=new Int32Array(w),b=new Int32Array(w);let F=0,j=j0;
  for(;j<L;j++){
   if(!t)F+=V[j];
   else {const r=j&mask,x=Math.min(a[r],b[r]);if(V[j])a[r]++;else b[r]++;F+=Math.min(a[r],b[r])-x;}
   if(F>=B){j++;break;}
  }
  if(F<B)return {B,L,last,horizon:bands.length,j0,unused:L-j0,first:bands.slice(0,6),bandWidths:bands.map(b=>b[1]-b[0])};
  bands.push([j0,j,F]);j0=j;let z=0;
  for(let i=0;i<L;i++){const x=V[i];V[i]=z;z^=x;}
 }
}
for(const [N,H,k] of [[1000,16,4],[10000,32,14],[50000,64,29],[100000,32,75],[100000,64,50],[100000,128,30]]){
 const [p,A]=diagonal(N),z=cert(A,H);
 if(z.horizon!==k)throw Error("certificate "+[N,H,z.horizon,k]);
}
```
## Exact phase minimization: the staircase is greedy-optimal for this criterion

The independent residue flips above are a relaxation. For the exact parity bank, let C_t on a period w>=t (w a power of two) be the span of the first t Pascal columns. Pair residues i and i+w/2, retaining their individual costs for mask 0 or 1. If t<=w/2, then C_t consists of (u,u) with u in the corresponding shorter code: add the two costs for each fixed bit. If t>w/2, then C_t consists of (u,u XOR v), with unrestricted u and v in the shorter code C_(t-w/2). Indeed the low columns span every first-half vector, whereas the high columns vanish on the first half and on the second half are precisely the first t-w/2 shorter columns. For each pair, minimize over u=0,1 with v fixed, then recurse on v. This gives the exact minimum number of ones in the band, in O(w) operations with the residue cost counts supplied. The two base cases t=0 and t=w are forced zero or wholly unconstrained. It is an exact minimum over all input parity sequences, but is not an exact characterization of actual integer staircase safety.

Choosing the earliest sufficient band end at each step is optimal among disjoint consecutive bands for this criterion: minimum over phases is monotone under interval inclusion. If an alternative staircase succeeds, the greedy first band ends no later, then the next greedy band starts no later and can include the entire next alternative band, and so on. The exact phase law improves the receipt at 99,991 to **104, 79, 51, 30 arbitrary appends** at half-gap caps 16,32,64,128 respectively. At 49,999, the H=64 horizon rises from 29 to 30. A direct enumeration of every phase at widths 1,2,4,8,16 matched all 820 tested cost profiles.

```js
function polar(c0,c1,t){let w=c0.length;if(!t)return c0.reduce((a,b)=>a+b,0);if(t===w)return c0.reduce((a,b,j)=>a+Math.min(b,c1[j]),0);
 const n=w/2,a=new Int32Array(n),b=new Int32Array(n);
 for(let i=0;i<n;i++){if(t<=n){a[i]=c0[i]+c0[i+n];b[i]=c1[i]+c1[i+n];}
 else {a[i]=Math.min(c0[i]+c0[i+n],c1[i]+c1[i+n]);b[i]=Math.min(c0[i]+c1[i+n],c1[i]+c0[i+n]);}}
 return polar(a,b,t<=n?t:t-n);
}
function exact(A,H){
 const B=Math.max(H,...A),L=A.length;let j0=0,last=0,V=Uint8Array.from(A,a=>a&1),bands=[];
 for(let i=0;i<L;i++)if(A[i]>1)j0=i+1;last=j0;
 for(let t=0;;t++){
  let w=1;while(w<t)w*=2;const mask=w-1,a=new Int32Array(w),b=new Int32Array(w);let j=j0;
  for(;j<L;j++){
   const r=j&mask;if(V[j])a[r]++;else b[r]++;
   if(polar(a,b,t)>=B){j++;break;}
  }
  if(polar(a,b,t)<B)return {B,L,last,horizon:bands.length,j0,unused:L-j0,first:bands.slice(0,6)};
  bands.push([j0,j]);j0=j;let z=0;
  for(let i=0;i<L;i++){const x=V[i];V[i]=z;z^=x;}
 }
}
const [q99,A99]=diagonal(100000);
if(q99!==99991||[16,32,64,128].map(H=>exact(A99,H).horizon).join()!=="104,79,51,30")throw Error("exact phase bank");
```
