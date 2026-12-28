# Whole Collatz address return: an all-positive-seed depth-50 theorem

## Statement
Use the accelerated odd Collatz map on positive odd u>1. A strict whole-address return at r odd transitions means v>u, 4u+1 divides 4v+1, and every intervening odd checkpoint is >=u. There is exactly one such triple (u,r,v) with 1<=r<=50:
[
(47,19,425).
]
The address multiplier is 9, since 189 -> 1701. This strengthens the earlier depth-21 whole-address census (shared derived theorem, not its private source text), and is **not** bounded by a chosen seed height. It excludes every other no-drop whole-address return through 50 odd transitions, not arbitrary returns with intervening drops.

## Exact finite cover
Write K_i for accumulated halvings after i odd transitions, K=K_r, P=3^r,T=2^K. Then
[
Tv=Pu+C,\quad C=\sum_{i=0}^{r-1}3^{r-1-i}2^{K_i}.
]
The positive residual E=4C+T-P equals (bT-P)(4u+1) if 4v+1=b(4u+1). Indeed K_i>=i implies C>=3^r-2^r, so E>=3P-4*2^r+T>0 (T>=2^r). Since both odd-addresses are 5 mod 8, b=1 mod8, b>=9. Thus bT>P. Let b0 be the least integer satisfying these three conditions. We can bound u by E/(b0 T-P), independent of any guess about a probable multiplier.

If u>=100, no-drop gives
2^{K_i}=(u/u_i) prod_{j<i}(3+1/u_j)<=(301/100)^i.
Let h_i=floor(log_2((301/100)^i)), calculated by exact integer comparison. Every admissible r,K satisfies r<=K<=h_r and K_i<=min(h_i,K-r+i). Consequently the certified upper affine carry is
C_max(r,K)=sum_i 3^{r-1-i} 2^{min(h_i,K-r+i)}.
The universal seed ceiling for each sector is floor(((4 C_max+T-P)/(b0 T-P)-1)/4). In the implementation we take sequential integer floors, which agree for nonnegative viable sectors. Small seeds u<100 are handled directly.

**Hybrid census:** Set B to the maximum ceiling among 1<=r<=50 and K-r>=5. It is 50336464, at (r,K)=(50,55). All positive odd u<=B are scanned, stopping on the first drop; every r<=50 is tested. No-drop sparsity makes the total 87,433,307 odd transitions. Integer Number arithmetic is exact up to the conversion threshold 2^50 at an odd checkpoint (the preceding multiplication and the address arithmetic fit inside 2^53); continue with BigInt beyond that threshold.

There are only 14 sectors with ceiling >B, all with excess K-r<=4. Instead of scanning their possibly enormous seed intervals, enumerate all weak compositions of K-r over r valuation slots. Each word specifies exactly one odd residue modulo 2T:
u=(T-C)P^{-1} mod 2T.
This is necessary because the final v is odd; intermediate guard failures would be filtered by physical replay. All these large-sector ceilings are strictly smaller than 2T, so there is at most one candidate above B. The code checks the inverse and this inequality. It enumerates all 335,987 words and finds 0 candidate starts above B. Thus the direct scan covers every possible start, even though B was not a chosen height cutoff.

Result: [[19,"47","425","9"]]. This independently reproduces the depth-21 witness and extends its uniqueness through 50. No finite bound on all depths is inferred.

```js
function bank(r){
 let P=3n**BigInt(r),caps=[];
 for(let i=0;i<=r;i++){
   let num=301n**BigInt(i),den=100n**BigInt(i),k=0;
   while((den<<BigInt(k+1))<=num)k++;
   caps.push(k);
 }
 let out=[];
 for(let K=r;K<=caps[r];K++){
   let T=1n<<BigInt(K),b=P/T+1n;
   if(b<9n)b=9n;
   b+=(9n-b%8n)%8n;
   let D=b*T-P,C=0n;
   for(let i=0;i<r;i++)C+=3n**BigInt(r-1-i)*(1n<<BigInt(Math.min(caps[i],K-r+i)));
   let u=((4n*C+T-P)/D-1n)/4n;
   let n=1n;for(let i=1;i<=K-r;i++)n=n*BigInt(K-i)/BigInt(i);
   out.push([K,u,n]);
 }
 return out;
}
const R=50;
let U=0n,sparse=[];
for(let r=1;r<=R;r++)for(let [K,u,n] of bank(r))
 if(K-r>=5&&u>U)U=u;
for(let r=1;r<=R;r++)for(let [K,u,n] of bank(r))
 if(u>U)sparse.push([r,K,u,n]);
let result=[],steps=0;
function big(u,v,depth){
 let w=BigInt(v),x=BigInt(u),q=4n*x+1n;
 for(let i=depth;i<=R;i++){
   if(i>depth){w=3n*w+1n;while(!(w&1n))w>>=1n;steps++}
   if(w<x)break;
   if(w>x&&(4n*w+1n)%q===0n)result.push([i,String(u),String(w),String((4n*w+1n)/q)]);
 }
}
for(let u=3;u<=Number(U);u+=2){
 let v=u,q=4*u+1;
 for(let i=1;i<=R;i++){
   v=3*v+1;while(v%2===0)v/=2;steps++;
   if(v<u)break;
   if(v>2**50){big(u,v,i);break}
   if(v>u&&(4*v+1)%q===0)result.push([i,String(u),String(v),String((4*v+1)/q)]);
 }
}
let leaves=0,cands=0;
for(let [r,K,cap,n] of sparse){
 let T=1n<<BigInt(K),M=2n*T,P=3n**BigInt(r),inv=1n;
 for(let k=1;k<Math.ceil(Math.log2(K+1))+1;k++)inv=(inv*(2n-P*inv))&(M-1n);
 if((inv*P)%M!==1n||cap>=M)throw Error("inverse or multiple representatives");
 let count=0;
 function visit(i,k,c,e){
   if(i===r){
     if(e!==0)return;
     count++;leaves++;
     let u=((T-c)*inv)&(M-1n);
     if(u<=U||u>cap)return;
     cands++;
     let v=u;
     for(let j=0;j<r;j++){v=3n*v+1n;while(!(v&1n))v>>=1n;if(v<u)return;}
     if(v>u&&(4n*v+1n)%(4n*u+1n)===0n)
       result.push([r,String(u),String(v),String((4n*v+1n)/(4n*u+1n))]);
     return;
   }
   if(i===r-1){visit(i+1,k+1+e,3n*c+(1n<<BigInt(k)),0);return}
   for(let z=0;z<=e;z++)visit(i+1,k+1+z,3n*c+(1n<<BigInt(k)),e-z);
 }
 visit(0,0,0n,K-r);
 if(BigInt(count)!==n)throw Error("composition census");
}
console.log({U:String(U),steps,leaves,cands,result});
```

## Typed connections and next proof test
- [Same-address budget](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/same-address-descent/README.md): keep the affine offset, named seed, and odd endpoint. In contrast to fixed-factor CRT cylinders, a whole-address return gets a finite upper seed ceiling from a nonzero residual.
- [Height-volume envelope](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/height-volume-envelope/README.md): maximize within each exact (r,K) slice before combining, then enumerate only the sparse exceptional sectors.
- [Plasma L9960](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/wiki/theory/models_computation/burst_compression/L9960_three_step_binary_macro_exclusion/_index.md) is explicitly open and requires one fixed positive integer; this exclusion does not entail a whole-address return along such a trajectory.
- [Signed table quotient and Fermat selector](https://github.com/eliottcassidy2000/math/commit/1aa809fc22898379457bb698b3e775e69b5d53de) concerns common-factor persistence, not division by the entire varying start address. The new proof uses a different exact affine residual.
- Conversation exchange 6, characters 34125–46390, read in full. The cut interval splits the eight labels into three chains of lengths 3,3,2, while closing the cyclic step-three clock makes a single orbit; the joint 3/8 label repeats after 24. For twin primes, only midpoint 4 is exceptional to divisibility by six; 2 and 8 are not twin midpoints. These arithmetic and topological facts do not establish a developmental interaction law. The actual Collatz address multiplier's mod-8 constraint and the factor-3^2 return are a named arithmetic coincidence, not a transfer of the 3/8 cycle model.

Next: replace the dense seed scan with a bounded prefix residue compiler matched to (r,K) ceilings; the rare near-collisions b0*2^K≈3^r inflate the raw height bounds, yet sparse sectors can be cut by the terminal-odd residue. This is an exact finite horizon method; there is no proof that an arbitrary divergent positive orbit returns to its own address.
