# A nonzero Pascal slot may require three actual Lucas pulses

The [borrow-aligned support certificate](https://github.com/eliottcassidy2000/abstract-structures/blob/24eaf880352b161b90d1cd4ff60cbe0bd4aea32b/cards/marked-ray-escape/gilbreath-sheared-pascal-support-certificate.md) charges one pulse per occupied high Pascal coefficient. We retain the low-phase vector of each pulse and price the number of actual Lucas gates required to produce it. This is a stronger lower bound, even when many retained columns are discarded before pricing.

**Actual prime tape.** Every path to the newest 32 gaps has at least **727 odd skipped siblings** for every cone length n≥32,863. In particular, an even first failure with last earlier black depth ≤31 and n≥32,863 needs a prime gap of at least **1,458** in that terminal band. This is a permanent deadline certificate for that fixed band, not proof for a growing last-black depth or a bound on even skipped siblings.

## The pricing lemma

Use the [retarded pulse synthesis](https://github.com/eliottcassidy2000/math/blob/6c8ebf237ae8a564eba3c805cfd766a25e0e7af7/research/gilbreath_retarded_pascal_pulses_and_joint_prime_phase_tolls_20261214.md): at most H+r+1 terms 1[j is a submask of n−e−i], where H counts odd tolls, r bounds the right deletions, and 1≤e≤r+1. On the aligned P-phase chart of the cited support proof, write n=PQ+s, i=Pt+y. Keep the phases y for which ℓ(y)=floor((s−y−e)/P) is independent of e, and move t to w+ℓ(y)+1. This makes the high argument Q−w−1 in every kept phase. For any selected subset G of these phases define the dictionary D_s of binary vectors
`g_(e,j₀)(y)=1[j₀ is a submask of (s−y−e) mod P], y in G,`
over every e=1,…,r+1 and j₀=0,…,P−1. Include the zero vector.

In any aligned M-block, Pascal inversion on each column changes the high argument's particular Lucas basis vector into a singleton coefficient or zero, independently of y. If a pulse contributes nontrivially, its full contribution at the one high slot is therefore one member of D_s, not an arbitrary vector. For the observed high coefficient vector v among the chosen phases, charge 0 for v=0, 1 for a nonzero dictionary word, 2 for any other sum of two dictionary words, and 3 otherwise. The fourth category means *at least* three; it need not be realizable in the projected palette. Every pulse is spent at only one slot, so the sum of these charges over the M high slots is at most H+r+1. Minimize over all s and all M+1 candidate aligned start addresses w in the first 2M common rows. The projection G may be chosen independently for each s; this can only weaken the condition and cannot overcharge.

## Exact replay and scale comparison

Use P=64, M=256, r=31, and 24 evenly spaced phases chosen from the 33 retained phases for every s. There are 64·257=16,448 phase/window cases, each with 256 observed high vectors. The minimum truncated dictionary cost is 759, attained at (s,w)=(15,246) in the stated replay, so H≥759−31−1=727. The sieve uses the first 32,832 prime labels; n≥32,832+31 makes all reads legitimate. The same high support, when priced just as occupied slots on this very panel, can never charge more than 256 pulses. This isolates the gain from low-phase information rather than a deeper prime scan. By the [first-failure collar](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/marked-ray-escape/gilbreath-first-failure-terminal-collar.md) a first even orange cell arrives from one of the last r+1 source gaps if the last earlier black depth is at most r. Its starting height is at least H+2, giving 2(727+2)=1,458 for the full gap. This arithmetic implication does not assert that a gap of that size is sufficient.

```js
function gate(P,M,r,q){
const N=P*(2*M+1),lim=Math.ceil(N*(Math.log(N)+Math.log(Math.log(N))+1)),z=new Uint8Array((lim>>1)+1),a=new Uint8Array(N);
for(let p=3;p*p<=lim;p+=2)if(!z[p>>1])for(let j=p*p;j<=lim;j+=2*p)z[j>>1]=1;
let n=0;for(let p=3;p<=lim&&n<N;p+=2)if(!z[p>>1])a[n++]=(p>>1)&1;if(n!==N)throw Error('short sieve');
const mask=(1n<<BigInt(M))-1n,C=Array.from({length:P},()=>[]);
for(let y=0;y<P;y++){let x=0n;for(let t=0;t<=2*M;t++){x=((x<<1n)|BigInt(a[t*P+y]))&mask;
 if(t>=M-1){let v=x;for(let j=1;j<M;j*=2)v=(v^(v<<BigInt(j)))&mask;
 const h=v.toString(16).padStart(M/4,'0'),u=new Uint32Array(M/32);
 for(let j=0;j<u.length;j++)u[j]=parseInt(h.slice(h.length-(j+1)*8,h.length-j*8),16); C[y].push(u);}}}
let u=3*M,at=null,pmax=0;const out=new Uint32Array(M);
for(let s=0;s<P;s++){
 const K=[];for(let y=0;y<P;y++){const lo=Math.floor((s-y-1)/P),hi=Math.floor((s-y-r-1)/P);if(lo===hi)K.push([y,lo+1]);}
 const G=Array.from({length:q},(_,j)=>K[Math.floor((j+.5)*K.length/q)]);
 const one=new Set([0]);for(let e=1;e<=r+1;e++)for(let j=0;j<P;j++){let b=0;for(let l=0;l<q;l++)if((((s-G[l][0]-e)&(P-1))&j)===j)b|=1<<l;one.add(b);}
 const two=new Set(one),Q=[...one];for(let i=0;i<Q.length;i++)for(let j=0;j<i;j++)two.add(Q[i]^Q[j]);pmax=Math.max(pmax,Q.length);
 for(let w=0;w<=M;w++){
  out.fill(0);for(let l=0;l<q;l++){const [y,off]=G[l],col=C[y][w+off];
  for(let j=0;j<col.length;j++)for(let b=col[j];b;b&=b-1)out[32*j+31-Math.clz32(b&-b)]|=1<<l;}
  let c=0;for(let j=0;j<M;j++)if(out[j])c+=one.has(out[j])?1:two.has(out[j])?2:3;
  if(c<u){u=c;at=[s,w];}
 }
}
return {P,M,r,q,N,u,at,toll:u-r-1,pmax};
}
const v=gate(64,256,31,24);
if(v.N!==32832||v.u!==759||v.toll!==727||String(v.at)!=='15,246')throw Error(JSON.stringify(v));
```
