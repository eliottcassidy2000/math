# Retain the phase pattern, not just its support

**Permanent actual-prime certificate.** Using only the first 65,536 odd-prime labels, for every later endpoint n≥65,567 all wall paths into the newest 32 gaps skip at least **1,502 odd siblings**. Using 32,768 labels already gives **734**, at every endpoint n≥32,799. These are low-bit certificates, not wall control for older origins or for arbitrarily large starting heights.

## Put all safe phases in the same high window

Use the [exact retarded pulse decomposition](https://github.com/eliottcassidy2000/math/blob/6c8ebf237ae8a564eba3c805cfd766a25e0e7af7/research/gilbreath_retarded_pascal_pulses_and_joint_prime_phase_tolls_20261214.md). With at most r right deletions and H odd skipped siblings, the early prime labels are sums of at most H+r+1 indicators [j is a submask of n−e−i], with 1≤e≤r+1.

For P dyadic and P>r, write n=P Q+s. Take the **lifted** phases i=s+d+Pt, 0≤d<P−r, instead of reducing s+d immediately. Then

`n−e−i = P(Q−t−1)+(P−d−e)`

for **all** retained phases and all candidate e. The low block always lies in [0,P−1]. If a lifted phase exceeds P−1, it starts one block later in the original phase, so from the first 2PM labels one retains 2M−1 observations in every phase. Any 2M−1 consecutive high addresses contain a full aligned length-M block. Assume n≥2PM+r to ensure that these readouts all lie in the range of the pulse identity.

Write one pulse mask j=Pj'+m. For a given full high block, one pulse contributes to no address or to exactly one high Pascal address (j' modulo M). In the latter case its **whole vector** across the retained low phases is
`v(e,m)_d = 1[m is a submask of P−d−e]`.
All high-bit gates on the common block either kill the pulse or keep that vector. In particular a nonzero measured phase pattern outside this one-vector bank cannot be paid by one pulse; a measured vector outside its pairwise XOR bank cannot be paid by two. This is a strict refinement of counting which addresses are nonzero. It does not need independence of phases.

## Exact replay: charge zero, one, two, or at least three at each address

For P=64 and r=31, the 33-coordinate bank has 871 distinct vectors (including zero) and its pair-XOR bank has 296,661. For each s=0,…,63 and each M-window of the common length-(2M−1) tape, take a backward binary Pascal transform in each phase and transpose the coefficient matrix. At each high address add 0 if the pattern is zero, 1 if in the first bank, 2 if only in the second, and 3 otherwise. Sum over addresses, then minimize over s and all possible windows. The minima are 766 for M=256 and 1,534 for M=512. Since there are at most H+r+1 pulses in total and no pulse pays two high addresses, H is at least the minimum minus 32.

The lookup caps the charge at three: it does not assert every vector is realizable with three, or that one can choose the same allowed route and high gates for all the separate address prices. Both relaxations are in the safe direction.

```js
function certify(M){
 const P=64,r=31,q=33,L=2*M,lim=5000000,R=2**32;
 const sieve=new Uint8Array(lim>>1), b=[];
 for(let p=3;p*p<lim;p+=2)if(!sieve[p>>1])
   for(let j=p*p;j<lim;j+=2*p)sieve[j>>1]=1;
 for(let p=3;p<lim&&b.length<P*L;p+=2)if(!sieve[p>>1])b.push((p>>1)&1);
 if(b.length<P*L)throw Error("prime inventory");
 const one=new Set, two=new Set;
 for(let e=1;e<=r+1;e++)for(let m=0;m<P;m++){
   let c=0;for(let d=0;d<q;d++)if((m&(P-d-e))===m)c+=2**d;
   one.add(c);
 }
 const xor=(x,y)=>((x^y)>>>0)+R*((x>=R)^(y>=R));
 for(const x of one)for(const y of one)two.add(xor(x,y));
 const full=(1n<<BigInt(M))-1n, data=[];
 for(let a=0;a<P;a++){
   data[a]=[];let w=0n;
   for(let t=0;t<L;t++){
     w=((w<<1n)|BigInt(b[a+P*t]))&full;
     if(t<M-1)continue;
     let c=w;for(let j=1;j<M;j*=2)c=(c^(c<<BigInt(j)))&full;
     const dest=new Uint32Array(M/32);
     for(let j=0;j<dest.length;j++){dest[j]=Number(c&4294967295n);c>>=32n;}
     data[a].push(dest);
   }
 }
 let price=Infinity,witness;
 for(let t=0;t<M;t++)for(let a=0;a<P;a++){
   const active=Array.from({length:q},(_,d)=>data[(a+d)%P][t+(a+d>=P?1:0)]);
   let z=0;
   for(let j=0;j<M;j++){
     const w=j>>>5,k=j&31;let lo=0;
     for(let d=0;d<32;d++)if((active[d][w]>>>k)&1)lo|=1<<d;
     const v=(lo>>>0)+R*((active[32][w]>>>k)&1);
     if(v)z+=one.has(v)?1:two.has(v)?2:3;
   }
   if(z<price){price=z;witness=[a,t];}
 }
 return {M,banks:[one.size,two.size],price,witness,toll:price-r-1};
}
for(const M of [256,512])console.log(certify(M));
```
