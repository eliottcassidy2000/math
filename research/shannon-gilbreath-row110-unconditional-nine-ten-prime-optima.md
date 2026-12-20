# Unconditional optimality of the nine-test seed certificate

The [exact decision-diagram sufficiency proof](https://github.com/eliottcassidy2000/math/blob/7f7a94e9d3ed66d90211ab5f458783d21478ce22/research/shannon-gilbreath-row110-optimal-nine-prime-panel-decision-diagram.md) gives two zero-query panels for the full 262,144-gap prefix:
- nine tests {3,5,13,43,47,67,761,1223,1409};
- ten tests {3,5,7,13,17,47,67,71,761,1223}.

They are actually **unconditionally optimal in the observation model**, not just conditionally on including 3 and 5. No exact magnitude or interior/final position is supplied.

## Two additional disjoint obstructions

Heraclitus's [seven-list lower bound](https://github.com/eliottcassidy2000/math/blob/027bb7ce9222fa40cc6119c7029e9d313a98d2aa/research/heraclitus-gilbreath-row110-optimal-wheel-two-primitive-excursions.md) uses seven mutually disjoint complete rejection lists for individually bad endpoint-preserving tapes that pass 3 and 5:

```
{17,43,2593}
{19,67,1489}
{71,1409,1427,28319}
{13,154667}
{47,179,239}
{761,1237,2251,3659}
{1223,2549}
```

We found two further complete lists that are disjoint from all seven and from each other:

1. At raw indices 149684,149685, consecutive primes (2010703,2010721,2010727) give half-gaps (9,3). Replace by (7,5), which preserves both standard bands/parities and both endpoints but introduces midpoint 2010717=3^3*74471. The sole shifted interior position has complete prime-factor rejection list {3,74471}. Its changed row-110 segment at indices 149625..149631 is (3,1,4,1,1,1,3), instead of (1,1,0,1,1,1,1). Thus this tape is a real false completion for exact seed, even when all other raw values are fixed.
2. At raw indices 141721,141722, consecutive primes (1895513,1895521,1895533) give half-gaps (4,6). Replace by (6,4), preserving bands, parity and endpoints. Its midpoint is 1895525=5^2*75821, complete rejection list {5,75821}. At row110 indices 141706..141708, (2,0,2) becomes (0,0,0). It still respects the cap but fails equality of the exact seed.

All nine lists are disjoint. Any panel certifying exact row110 must reject all nine alternatives; each requires a different prime in its complete list. This proves nine as an absolute test-count lower bound, even if arbitrarily large prime tests are allowed or the panel excludes 3 or 5. In particular the nine-test panel is optimal.

For any largest prime below 1409, these two new witnesses force tests 3 and 5. The existing seven-list exhaustive bound then says seven additional tests cannot suffice below 1409. Therefore 1409 is the least possible maximum for a nine-test panel; the least possible overall maximum is 1223 from the already-known midpoint 3117427=1223*2549. At maximum1223, at least ten tests are necessary, and the ten-panel sufficiency proof attains it. This is an unconditional two-point Pareto frontier for the finite exact-seed observation model.

## Candidate panels at the optimal corner cutoffs

Using all 13 prior rejection lists, plus the two new ones, finite hitting-set enumeration gives exactly two candidate nine-panels with cut 1409 and four candidate ten-panels with cut 1223. This is an upper bound on the number of sufficient panels; exact whole-seed verification is still needed for the candidates beyond the two already proved.

```
9 tests:
3,5,13,43,47,67,761,1223,1409
3,5,13,43,47,67,1223,1237,1409

10 tests:
3,5,7,13,17,47,67,71,761,1223
3,5,13,17,43,47,67,71,761,1223
3,5,13,43,47,67,71,101,761,1223
3,5,13,43,47,67,71,761,1171,1223
```

Replay of the new bad tapes, using the actual prime fixture to test alternative gaps locally (the sufficiency verifier independently uses coarse bands only):
```js

function mandatory(cut=1409){
 const N=262144,D=110,S=new Uint8Array(3800000),P=[];for(let p=2;p<S.length&&P.length<N+2;p++)if(!S[p]){P.push(p);for(let j=p*p;j<S.length;j+=p)S[j]=1}
 const raw=Uint8Array.from({length:N},(_,i)=>(P[i+2]-P[i+1])/2),delta=new Int8Array(N),R=[raw];
 for(let i=0;i<N;i++){let x=raw[i];if(x>=3)delta[i]=((x-3)&2)?-2:2}
 for(let t=1;t<=D;t++){let a=R[t-1],b=new Uint8Array(a.length-1);for(let i=0;i<b.length;i++)b[i]=Math.abs(a[i]-a[i+1]);R.push(b)}
 function replay(j,k){let a=j,b=k,v=new Uint8Array(D+k-j+2),w=v.slice();v.set(raw.subarray(j,k+1));v[0]+=delta[j];v[k-j]+=delta[k];for(let t=1;t<=D;t++){let L=Math.max(0,a-1),U=Math.min(b,N-t-1),A=R[t-1],B=R[t],l=U+1,r=L-1;
 for(let z=L;z<=U;z++){let x=z>=a?v[z-a]:A[z],y=z+1<=b?v[z+1-a]:A[z+1],q=Math.abs(x-y);w[z-L]=q;if(q!==B[z]){l=Math.min(l,z);r=z;if(z===0&&q>1)return ['wall',t,q]}}
 if(r<l)return null;v.set(w.subarray(l-L,r-L+1));a=l;b=r;
 }return ['seed',a,b,Array.from(v.subarray(0,b-a+1)),Array.from(R[D].subarray(a,b+1))]}
 let out=[];
 for(let omit of [3,5]){const M=new Uint8Array(P.at(-1)+100).fill(1);for(let p of P){if(p===2||p===omit||p>cut)continue;for(let i=2*p;i<M.length;i+=p)M[i]=0}
 let ct=0,bad=[];for(let j=0;j<N;j++)if(delta[j]){let shift=2*delta[j];for(let k=j+1;k<N&&M[P[k+1]+shift];k++){if(delta[k]!==-delta[j])continue;ct++;let v=replay(j,k);if(v){let factors=[];for(let t=j+2;t<=k+1;t++){let x=P[t]+shift,n=x,fs=[];for(let p of P){if(p*p>n)break;while(n%p===0){fs.push(p);n/=p}}if(n>1)fs.push(n);if(fs.length>1)factors.push([x,fs])}
 bad.push({j,k,v,factors});if(bad.length>=20)break}
 }if(bad.length>=20)break}
 out.push({omit,ct,bad});}
 return out
}

console.log(mandatory(1409));
```

No conclusion about infinite seed renewal follows from this finite Pareto optimum.
