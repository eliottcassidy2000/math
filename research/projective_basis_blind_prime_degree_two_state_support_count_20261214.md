# Two carry states count normal-basis-blind bank sizes in prime degree

The [gcd-stratum criterion](https://github.com/eliottcassidy2000/abstract-structures/blob/68025f7303751de4481b4ce781969a3023181304/cards/marked-ray-escape/frobenius-necklace-normal-basis-change-orbits.md) says a coordinate rule surviving every change of Frobenius normal basis must keep whole strata. For \(q=2\) or \(3\) and prime extension degree \(\ell\nmid q\), their **distinct attainable sizes** can be counted and unranked with two carry states per digit. This counts sizes, not the generally greater number of unions of strata realizing them. The rational sites are reserved throughout.

Put \(f=\mathrm{ord}_{\ell}(q)\), \(r=(\ell-1)/f\) and \(B=q^f-1\). Then the exact nonrational support is
\[
 B\left\{\sum_{j=1}^r k_j B^{j-1}: 0\le k_j\le q\binom rj\right\}.
\]
For example, over \(\mathbf F_{2^{31}}\) there are **15,116,127** supported sizes under a blind rule, including the empty and full banks. With a chosen normal basis the feasible sizes are *all* multiples of 31 up to \(2^{31}-2\). Passing from count-only to an actual basis-blind size certificate does not require factoring beyond the common degree \(f\).

## Why the coins have binomial supplies

The polynomial \(z^\ell-1\) has the linear factor \(z-1\) and \(r\) distinct other irreducibles, each of degree \(f\): the roots of \(\Phi_\ell\) have Frobenius orbit length \(f\). The cyclic module is a CRT product. A gcd stratum chooses exactly which factors have nonzero components. For a fixed \(j\)-subset of the nonrational factors, the stratum with zero component at \(z-1\) has size \(B^j\), and the stratum with nonzero component there has size \((q-1)B^j\). All \(j=0\) strata comprise the reserved affine rational points. With \(N=\binom rj\) choices each, the scaled contributions at \(j\ge1\) have the form \(a+(q-1)b\), \(0\le a,b\le N\). The intervals \([(q-1)b,(q-1)b+N]\) leave no gaps when \(q\le3\) since \(N\ge1\). Thus the bounded coefficient range is precisely \([0,qN]\). For larger \(q\) these intervals can have holes and the present two-state assertion is not claimed.

## Two carry states per position, even when coefficients exceed the base

After dividing by \(B\), write the weights as \(B^i\) and their bounds as \(K_i=q\binom r{i+1}\). Process base-\(B\) digits of the target from least significant first. For a fixed feasible low-digit prefix, the set of possible outgoing carries is always \([0,U]\). Initially it is \(\{0\}\). Given the next digit \(d\) and at most \(K_i\) copies at this position, the input sum \(c+k_i\) ranges over the whole interval \([0,U+K_i]\). The digit is impossible if \(d>U+K_i\); otherwise the next carry interval is exactly \([0,\lfloor(U+K_i-d)/B\rfloor]\).

Let \(H_0=0\) and \(H_{i+1}=\lfloor(H_i+K_i)/B\rfloor\). The previous update shows that \(U\) is either \(H_i\) or \(H_i-1\) at every position. In fact subtracting one in \(U\) and a digit at most \(B-1\) can subtract at most one from the next quotient. Denote the state by \(\epsilon=H_i-U\). For a target successor \(V=H_{i+1}-\epsilon'\ge0\), the digits yielding it are the interval
\[
 [0,B-1]\cap[U+K_i-BV-(B-1),\ U+K_i-BV].
\]
Its width plus one is the transition multiplicity. A suffix count has boundary value \(U+1\) after the last supplied digit, because each terminal carry \(0,\ldots,U\) gives a different size. The whole computation uses \(O(r)\) arithmetic operations: at most four transitions per layer, no enumeration of digits or strata. The same suffix weights unrank in an explicitly chosen least-significant-first order (not ordinary numerical order), and unranking a uniform integer in the count range samples a uniform *feasible size*.

To get coefficients for a requested size, record the upper carries during the forward test. If the chosen successor carry is \(c'\), take predecessor \(c=\max(0,Bc'+d-K_i)\), then use coefficient \(Bc'+d-c\) and continue backward. The interval update guarantees that \(c\) is in the recorded allowed range. Recover \(a,b\) by taking \(b=\min(N,\lfloor k_i/(q-1)\rfloor)\) and \(a=k_i-(q-1)b\). One may then select any \(a,b\) strata of the two stated kinds under a fixed ordering of the *polynomial factors*: this does not choose a normal basis. The recurrence is a different carry problem from the [basis-blind prime-power walk](https://github.com/eliottcassidy2000/math/blob/18c9d7fb7fd801aec5840aa1c471de637b0da5ef/research/projective_frobenius_basis_blind_prime_power_walk_exact_carry_cost_20261214.md), where the ring has repeated factors and the question is physical edit cost, not size support.

## Replay

The independent subset-support comparison checks membership, distinct unrank outputs and recovered coefficients on 15,812 explicit targets, including synthetic cases with genuine carries.
```js

function codec(B,K){
 const r=K.length,H=[0n],T=[],lo=(a,b)=>a<b?a:b,hi=(a,b)=>a>b?a:b;
 for(let j=0;j<r;j++){
  const s=H[j]+K[j],h=s/B;H.push(h);T[j]=[[],[]];
  for(let e=0;e<2;e++)if(H[j]>=BigInt(e))for(let n=0;n<2;n++){
   const u=h-BigInt(n);if(u<0n)continue;
   const v=s-BigInt(e)-B*u,l=hi(0n,v-(B-1n)),w=lo(B-1n,v);
   if(l<=w)T[j][e].push([n,l,w]);
  }
 }
 const suffix=Array(r+1);suffix[r]=[H[r]+1n,H[r]];
 for(let j=r-1;j>=0;j--)suffix[j]=[0,1].map(e=>T[j][e].reduce((z,[v,l,h])=>z+(h-l+1n)*suffix[j+1][v],0n));
 function witness(n){
  n=BigInt(n);if(n<0n)return null;let U=0n;const ds=[],upper=[0n];
  for(const k of K){const d=n%B;n/=B;if(d>U+k)return null;U=(U+k-d)/B;ds.push(d);upper.push(U);}
  if(n>U)return null;
  const a=[];for(let j=r-1;j>=0;j--){const s=B*n+ds[j],u=hi(0n,s-K[j]);a[j]=s-u;n=u;if(n>upper[j])throw Error("traceback");}
  return a;
 }
 function unrank(k){
  k=BigInt(k);if(k<0n||k>=suffix[0][0])return null;let e=0,n=0n,x=1n;
  for(let j=0;j<r;j++){
   let ok=false;for(const [v,l,h] of T[j][e]){
    const z=suffix[j+1][v],w=(h-l+1n)*z;if(k>=w){k-=w;continue;}
    n+=x*(l+k/z);k%=z;e=v;ok=true;break;
   }
   if(!ok)throw Error("unrank");x*=B;
  }
  return n+x*k;
 }
 return {B,K,H,T,total:suffix[0][0],witness,unrank};
}
function field(q,p){
 q=BigInt(q);let f=0,t=1n,L=BigInt(p);
 do{t=t*q%L;f++;if(f>=p&&t!==1n)throw Error("invalid pair");}while(t!==1n);
 const r=(p-1)/f,B=q**BigInt(f)-1n,K=[];let j=1n;
 for(let k=1;k<=r;k++){j=j*BigInt(r+1-k)/BigInt(k);K.push(q*j);}
 return {f,r,...codec(B,K)};
}
function brute(a){
 let S=new Set([0n]),b=1n;for(const k of a.K){const T=new Set();for(const s of S)for(let j=0n;j<=k;j++)T.add(s+b*j);S=T;b*=a.B;}
 if(a.total!==BigInt(S.size))throw Error("count");
 const R=new Set();for(let i=0n;i<a.total;i++){const n=a.unrank(i),w=a.witness(n);
  if(!S.has(n)||R.has(n)||!w||w.some((k,j)=>k<0n||k>a.K[j])||
     w.reduce((s,k,j)=>s+k*(a.B**BigInt(j)),0n)!==n)throw Error("witness");
  R.add(n);
 }return S.size;
}
function replay(){
 let n=0;for(const [q,p] of [[2,3],[2,5],[2,7],[2,17],[3,2],[3,5],[3,13]])n+=brute(field(q,p));
 for(let B=2;B<=7;B++)for(let k=0;k<6;k++)n+=brute(codec(BigInt(B),[BigInt(k),2n,4n,1n]));
 return n;
}
if(replay()!==15812||field(2,31).total!==15116127n)throw Error("support count");
if(field(2,127).total!==154167879236838142124226309685669455n)throw Error("big support count");
```
