# After a dyadic unmarked burst, quadratic live credit is a radical-fiber count

Start with a fixed right-diagonal parity word, and let exactly t=2^k new half-gaps arrive without revealing their parities. Assume an independent [suffix certificate](https://github.com/eliottcassidy2000/math/blob/f3ef819a0388db4bdfa340c01e8539a4b8234017/research/weil-gilbreath-coarse-reset-large-unmarked-burst-and-last-gap.md) has made the relevant driver positions binary on every branch. Then the parity uncertainty consists of independent flips on the 2^k residue fibers of the address modulo t. On **any common interval** the exact guaranteed count over unconstrained parity histories is

    Σ_(x mod t) min( W_x, N_x−W_x ),

where N_x is the number of its sites in fiber x and W_x is the number of live sites there for the all-zero append-parity phase. This is the dyadic full-bank case of the [Pascal scan](https://github.com/eliottcassidy2000/math/blob/5db47ac04e3f40b427d3629f8c74073552e7f87e/research/gauss-gilbreath-pascal-scan-unmarked-append-certificate.md). The extra compression below computes the count by **one polar rank and one affine system** on a quadratic block.

On an aligned block of width 2^m, m≥k, write x for its k low bits and y for its h=m−k high bits. Suppose the zero-phase facing register is quadratic Q(x,y). The y-quadratic is the same on every x-fiber. Write Q(x,y)=a(x)+q(y)+ℓ_x(y), where q(0)=0, and ℓ_x is a linear form affine in x. Let the polar rank of q be 2s and its radical be R. Put

    J = #{ x : (q+ℓ_x)|_R = 0 }.

This is zero or a power of two, since q is linear on R and the conditions on x are affine linear. The exact uniform count on the block is

    2^(m−1) − J·2^(h−s−1).

If h=s=0 the factor is 1/2 and the formula still gives zero, as expected. Each fiber with a nonzero radical restriction is balanced; otherwise its signed Walsh imbalance has magnitude 2^(h−s), from pairing the active symplectic variables. An independent flip chooses the smaller count in each fiber, so no fixed global rank or sign of Q+flip(x) is needed.

### Why the flips are genuinely independent

Modulo two, one new diagonal is its new bit plus the prefix sum of the old one. Summing the kth binomial column over j'<j produces the (k+1)st column at j. Thus after t appends their unknown bits multiply the first t binomial columns. Modulo two these columns depend only on j mod 2^k and the square table of the t residue addresses is triangular with diagonal one. Their span is exactly all functions of the residue. This also proves the arbitrary-interval formula, even on a partial block. Keep the counts for the same residue together across disjoint subintervals: independently minimizing each interval can lose the shared flip. If additional information constrains append parities, the same formula remains a lower bound but may no longer be exact.

### A checked block after four unmarked appends

On the coarse prefix of 32,768 consecutive prime half-gaps ending at 386,119, allow four unknown half-gaps at most 16. The coarse reset and the named binary suffix update put the latest possible binary starting index at 15,361. In the 16-site block starting at depth address 16,208, the all-zero phase has four low-residue fiber counts (2,2,2,0). In Boolean notation its polynomial has monomial masks 0,3,4,5,9,10. The high restriction has zero polar rank; its radical condition holds at exactly one of the four low residues. Thus every allowed parity phase gives at least six live sites. If the block is split into two halves and optimized separately, each guarantees two, losing two units of credit. The exact prefix credit is

    0,0,0,0,1,1,2,2,2,3,3,3,4,5,6,6.

In particular the fifth live hit is forced by the fourteenth site and the sixth by the fifteenth. This is a finite block after a verified reset, not a proof that prime gaps produce enough such blocks at all scales.

This combines [joint affine prefix screens](https://github.com/eliottcassidy2000/math/blob/22a76888c92ff965597a9b247c6e8443c2a2f44c/research/cauchy-gilbreath-uniform-quadratic-prefix-shared-parity.md), [the older same-phase Collatz cylinders](https://github.com/eliottcassidy2000/math/blob/d90339b608ab80b357a72cd779056c63fe4d338b/research/collatz-mechanical-cylinder-capacity-lift-fence.md), and [the Paley incidence recovery test](https://github.com/eliottcassidy2000/math/blob/19121b25b78d3273e07dcd012cac430e89f2b7d5/research/weil-paley-elliptic-three-erased-trace-rows-and-odd-unicycles.md). The common operation is grouping observations by a named fiber before minimizing; the particular radical count belongs only to the quadratic-facing model.

## Replay

1,920 finite quadratic families and the marked prime-prefix block. The rank witness in the proof can be evaluated by Gaussian elimination; the replay enumerates the small radical and the low variables for simplicity.

```js
function encode(N){
 const last=Math.ceil(2*N*Math.log(2*N)),P=[];const b=new Uint8Array(last);
 for(let i=2;P.length<N+2&&i<last;i++)if(!b[i]){P.push(i);for(let j=i*i;j<last;j+=i)b[j]=1;}
 if(P.length!==N+2)throw Error("prime sieve");
 let A=new Uint8Array(N),M=0;
 for(let i=0;i<N;i++){let x=(P[i+2]-P[i+1])/2;const v=x>=3?3+4*((x-3)>>2)+((x-3)&1)+2:x;M=Math.max(v,M);A[N-1-i]=x&1;}
 for(let h=1;h<N;h*=2)for(let i=0;i<N;i++)if(i&h)A[i]^=A[i^h];
 return {A,M,p:P.at(-1)};
}
function check(){
const par=x=>{let a=0;for(;x;x&=x-1)a^=1;return a;};
const pc=x=>{let a=0;for(;x;x&=x-1)a++;return a;};
const poly=(p,x)=>p.reduce((a,b)=>a^+((x&b)===b),0);
function field(m,k,terms){
 const h=m-k, Y=1<<h,U=1<<k;
 const q=Array.from({length:Y},(_,y)=>poly(terms,y<<k)^poly(terms,0));
 const p=Array.from({length:h},(_,i)=>Array.from({length:h},(_,j)=>q[(1<<i)^(1<<j)]^q[1<<i]^q[1<<j]).reduce((a,b,j)=>a|(b<<j),0));
 const R=[];for(let y=0;y<Y;y++)if(!p.some(w=>par(w&y)))R.push(y);
 const rank=h-Math.log2(R.length);
 let live=0;
 for(let x=0;x<U;x++)if(R.every(y=>poly(terms,(y<<k)|x)===poly(terms,x)))live++;
 return ((1<<m)-live*2**(h-rank/2))/2;
}
let seed=468, tests=0;
for(let m=3;m<=6;m++)for(let k=0;k<=Math.min(3,m);k++)for(let j=0;j<120;j++){
 const terms=[];for(let z=0;z<(1<<m);z++)if(pc(z)<=2){seed=(Math.imul(seed,1664525)+1013904223)>>>0;if((seed>>>16)&1)terms.push(z);}
 let exact=1<<m;
 for(let f=0;f<(1<<(1<<k));f++){
  let w=0;for(let x=0;x<(1<<m);x++)w+=poly(terms,x)^((f>>(x&((1<<k)-1)))&1);
  exact=Math.min(exact,w);
 }
 if(field(m,k,terms)!==exact)throw Error([m,k,terms,exact,field(m,k,terms)]);
 tests++;
}
const {A,M}=encode(32768);
let states=[[A,14899]];
for(let t=0;t<4;t++){const next=[];for(const [A,r] of states){
 let k=r,u=M-1;while(k<A.length&&u>0)u-=A[k++];if(u>0)throw Error("suffix");
 for(let z=0;z<2;z++){const B=new Uint8Array(A.length+1);B[0]=z;for(let j=0;j<A.length;j++)B[j+1]=B[j]^A[j];next.push([B,k]);}}
 states=next;
}
const start=16208, q=16;
const best=(l,r)=>Math.min(...states.map(([A])=>A.slice(l,r).reduce((a,b)=>a+b,0)));
const v=Array.from({length:q},(_,i)=>best(start,start+i+1)), frame=states[0][0].slice(start,start+q), t=frame.slice();
for(let b=1;b<q;b<<=1)for(let j=0;j<q;j++)if(j&b)t[j]^=t[j^b];
const terms=Array.from(t).flatMap((x,i)=>x?[i]:[]);
if(JSON.stringify(v)!=='[0,0,0,0,1,1,2,2,2,3,3,3,4,5,6,6]'||best(start+8,start+16)!==2||Math.max(...states.map(x=>x[1]))!==15361||field(4,2,terms)!==6)throw Error("prime block");
console.log([tests,terms,v]);
}
check();
```
