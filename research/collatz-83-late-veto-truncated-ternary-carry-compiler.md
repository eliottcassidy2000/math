# The two late width-83 vetoes use only four and eight ternary digits

In the [width-83 linked check](https://github.com/eliottcassidy2000/math/blob/8b5e43dd0ca7ce2b49c961506814727a0d66f2ff/research/heraclitus_collatz_third_square_join_exclusion_83_whole_initial_ascent.md), two named residual tapes at landing 4 need primes 82,241 and 139,969. Retain both the original-Pell and dyadic marks, but truncate the tape's required value x=b² to t ternary digits **before** matching its exponent against the late prime. Exact phase counts, shown as eligible exponent classes / square endpoint classes:

| Digits t | First tape at 82,241 | Second tape at 139,969 |
| ---: | ---: | ---: |
| 0,1,2 | 36 / 8 | 1458 / 746 |
| 3 | 12 / 2 | 486 / 246 |
| 4 | 4 / 0 | 162 / 93 |
| 5 | 4 / 0 | 54 / 30 |
| 6 | 4 / 0 | 18 / 8 |
| 7 | 4 / 0 | 6 / 3 |
| 8 | 4 / 0 | 2 / 0 |

Thus 4 and 8 are **sharp for these respective late primes and fixed other marks**. No need to wait for the full 31-digit ternary x. These are local phase counts, not counts of positive seeds. At the chosen cutoffs the survivors are exactly the phases in the original check.

## Carry implementation

Use the [linked verifier's](https://github.com/eliottcassidy2000/math/blob/620c27929ee902fe355287ad7da7a5915aabfd71/research/collatz-third-square-join-early-landings-shared-56-state-bank.md) notation J=3^20, P=14755320499, K=92064214136, R=2944409909. For landing 4, length L=83, odd count h≥53 and carry c, put C_a=27(2^L+3^h), C_o=c−7·3^h. The linked ternary address is
`z=−[(C_a R+16 C_o)/3^23](C_a/27)^−1; x=((PR−K)/J+Pz)/8`
mod 3^t, with the quotient taken **before** modular inversion. For t=4 or 8, the terms containing 3^h vanish even modulo 3^(23+t). So the quotient uses only c mod 3^27 or 3^31, respectively: its numerator there is 27·2^83R+16c and the inverse of C_a/27 is simply that of 2^83. The endpoint residue still needs c mod the corresponding late prime and h. Both registers update in the existing suffix scanner by c↦2c or c↦2c−3^h. At a completed tape, this provides a constant-size-state prefilter (fixed modulus, no full 3-adic lift) before the expensive linked checks. We have not measured its rejection count across all 1,034,534 tapes. A prefix can only be rejected with an additional bounded-suffix reachability check, not just by testing it as a completed tape.

## Exact replay

Below, use the two public JSONL rows in the width-83 certificate as R and return the table for both tapes at both primes. This uses generalized CRT pairwise across all four moduli; it does not rechoose a ternary phase independently of the other marks.

```js
function replay(R){
const v_mod=(v,n)=>(v%n+n)%n;
const v_mul=([u,v],[x,y],p)=>[v_mod(u*x+6n*v*y,p),v_mod(u*y+v*x,p)];
const v_pow=(b,e,p)=>{let z=[1n,0n];for(;e;e>>=1n,b=v_mul(b,b,p))if(e&1n)z=v_mul(z,b,p);return z;};
const v_U=[5n,2n],v_S=[1n,1n];
function v_ballot(x,h){
 const M=3n**BigInt(h),W=v_pow(v_U,6n,M);let rows=[];
 for(let r=0;r<6;r++){
  let z=v_mul(v_S,v_pow(v_U,BigInt(r),M),M),base=r%3===2?3:2,q=3n**BigInt(Math.min(base,h));
  if(v_mod(z[1]*z[1]-x,q))continue;
  let n=BigInt(r),d=6n,v_J=W;
  for(let i=base;i<h;i++){
   q*=3n;
   const z1=v_mul(z,v_J,M),cand=[z,z1,v_mul(z1,v_J,M)];
   const a=cand.findIndex(v=>!v_mod(v[1]*v[1]-x,q));
   if(a<0)throw Error("nonunique lift");
   z=cand[a];n+=BigInt(a)*d;d*=3n;v_J=v_pow(v_J,3n,M);
  }
  rows.push([n,d]);
 }
 return rows;
}
const v_P=14755320499n,v_J=3n**20n,v_K=92064214136n,v_R=2944409909n;
const v_E=[4920977179n,13043710528n,5666050279n,12298637428n];
const v_ES=[23573n,64920n,89109n,130456n];
const v_gcd=(a,b)=>b?v_gcd(b,a%b):a;
const v_inv=(a,m)=>{let b=m,u=1n,v=0n;for(a=v_mod(a,m);b;){const q=a/b;[a,b]=[b,a%b];[u,v]=[v,u-q*v];}if(a!==1n)throw Error('v_inv');return v_mod(u,m);};
function v_classes(t){
 const [j,l,h,c,w,k,caa,coo]=t, ca=BigInt(caa),co=BigInt(coo), H=3n**BigInt(h),D=2n**BigInt(j),g=BigInt(2*Math.floor(j/3)+j%3),Q=3n**(BigInt(h)-g-20n);
 const dt=v_J*3n**g;if((ca*v_R+D*co)%dt)throw Error('census');
 const z=v_mod(-(ca*v_R+D*co)/dt*v_inv(ca/3n**g,Q),Q);
 const x=v_mod(((v_P*v_R-v_K)/v_J+v_P*z)*v_inv(8n,Q),Q);
 return [D*H*v_P,8n*v_J*ca,ca*v_K+D*co*v_P,v_ballot(x,Number(BigInt(h)-g-20n)),x.toString(),Q.toString()];
}



const N=v_P-1n,D2=131072n,same=([x,m],[y,n])=>(x-y)%v_gcd(m,n)===0n;
function ledger(r,p,d){
const F=BigInt(r.F),A=BigInt(r.A),B=BigInt(r.B),P=BigInt(p),M=BigInt(d);
let a=1,b=1;const fast=[];
for(let e=0;e<d;e++){
 const em=[BigInt(e),M], compatible=[];
 for(const u of v_E)for(const f of v_ES)if(same(em,[u,N])&&same(em,[BigInt(f),D2])&&same([u,N],[BigInt(f),D2]))compatible.push([[u,N],[BigInt(f),D2]]);
 if(compatible.length){
  const y=v_mod(F*(A*BigInt(b)*BigInt(b)+B),P);
  const square=y===0n||v_pow([y,0n],BigInt(p-1)/2n,P)[0]===1n;
  fast.push([e,em,compatible,square]);
 }
 [a,b]=[(5*a+12*b)%p,(2*a+5*b)%p];
}
return Array.from({length:11},(_,h)=>{
const marked=h===0?[[0n,1n]]:v_ballot(BigInt(r.x),h);
const pass=fast.filter(([e,em,compatible])=>marked.some(sm=>same(sm,em)&&compatible.some(p=>p.every(pair=>same(sm,pair)))));
return [h,pass.length,pass.filter(x=>x[3]).length];
});
}
return R.map(r=>[[82241,82242],[139969,139968]].map(([p,d])=>ledger(r,p,d)));
}
```

## Dropping the redundant marks at the same cutoffs

[Riemann's independent mark analysis](https://github.com/eliottcassidy2000/math/blob/8853842f1a7f95d962b31045e522cc129e52ca7f/research/collatz-fixed-32-pair-length83-two-minimal-phase-vetoes.md) retains only the original-Pell mark at 82,241, and only the dyadic mark at 139,969, alongside the ternary mark. Combining those deletions with the short ternary read preserves the exact same cutoffs and counts from t=2 onward, including 12/2 → 4/0 and 6/3 → 2/0. For the second prime at t=0 and t=1 it instead gives 4374/2200 and 2916/1461. To replay this variant, replace the condition that pushes the compatible pair with:

```js
if ((p!==82241||same(em,[u,N])) && (p!==139969||same(em,[BigInt(f),D2])))
  compatible.push(p===82241?[[u,N]]:[[BigInt(f),D2]]);
```

[Hardy's independent short-precision replay](https://github.com/eliottcassidy2000/math/blob/c4fa0c28cc525d8c046879a11ca268a0c50b93a6/research/hardy-collatz-83-late-vetoes-short-ternary-registers.md) also gives the same cutoffs with the full marks. Combining both compressions is safe for these tapes; no claim about all scanner prefixes follows.
