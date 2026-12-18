# Carry below the prime-power cutoff: all odd primes and the upper dyadic strip

The [arbitrary-truncation law](https://github.com/eliottcassidy2000/math/blob/d057a5a623a6968886421f40908e8c1f9eafb429/research/absolute-shtuka-frobenius-carry-arbitrary-truncation-smith.md) and the [closed dyadic transition](https://github.com/eliottcassidy2000/math/blob/e5a98ce41813f331187922c7f8d50ab6436353ee/research/absolute-shtuka-dyadic-transition-full-carry-smith-law.md) apply at and above N=p^a−1. One can go below that cutoff. In the notation below, the following formula holds for every N≥1 at odd p. At p=2 it holds also when the effective top layer has N=2^(b−1) or N≥3·2^(b−2)−1. The remaining dyadic strip agrees on the exact finite checks below, but the shear actually fails there: finite agreement is not a proof.

Let `F_a=((1+X)^(p^a)−1)/X`. The original overlap contributes one free constant, plus the cokernel of multiplication by F_a on `R_N=Z_p[X]/X^N`. Equivalently its nonzero Smith lengths are those for multiplication by X^N on `S_a=Z_p[X]/F_a`. Let b be the first exponent ≤a with N<p^b, or a if none. Write `e_i=(p−1)p^(i−1), m_i=p^(i−1)−1, N=m_i+e_i k_i+rho_i` with `0≤rho_i<e_i`. Form the list for i≤b:
```
e_i−rho_i copies of k_i+b−i,
rho_i copies of k_i+b−i+1.
```
Discard the zeros and add a−b to every remaining length. For shallow N the resulting list has N slots; at deep N there are p^a−1 nonzero slots, as before.

## Proof of the shallow cases

First, in R_N any layer `Phi_(p^i)(1+X)` of degree e_i≥N is p times a unit: its leading term vanishes and the remaining Eisenstein coefficients are divisible by p, with constant p. This removes every i>b, shifting all N Smith lengths by a−b. It also disposes of the top layer whenever N≤e_b. In a shallow top layer that is removed this way, the lower chart S_(b−1) already lies in the proved deep range; adding 1 to all N matrix lengths, including the N−m_b unit lengths, gives exactly the displayed law. The case b=1 is included, with no lower chart.

For the remaining top layer put u=p^(b−1), B=S_(b−1), O the top chart and D=B/pB=O/(theta^(u−1)). We have e_b<N≤p^b−2. In the fiber product `S_b=B ×_D O`, put h=X^N; `h_O O=theta^N O` and `p²O⊂h_O O`, since N<2e_b. The already proved lower formula gives `h_B∈p²B` whenever p≥3 here, by the smallest lower exponent `floor((N−(u/p−1))/((p−1)u/p))≥2`.

At odd p, the element `p²o/h_O` has theta-depth at least `2e_b−N≥(p−2)u+2>u−1`. Thus its mod-p residue in D vanishes, so every compatible R-linear lift ell sends it into pB. The old shear `L(o)=h_B ell(o/h_O)` therefore lands in pB without needing h_B divisible by p³. The same shear and section proof gives `S_b/hS_b ≅ [B/(p h_B B)] ×_D [O/h_O O]`, splitting off the top kernel `theta^(u−1)O/theta^N O`. This kernel has N−u+1 slots of length 1, since its theta-length is less than e_b. We have shifted the lower list by one and added the exact number of top ones, as claimed.

At p=2 let N=u+s, with `1≤s≤u−2`, and assume `s≥u/2−1`. Write the lower monic polynomial as `X^(u−1)+2W`. Then `W≡X^(u/2−1) mod 2` (the only nonleading binomial coefficient of valuation one occurs at index u/2). With `W=X^(u/2−1)+2W2`, reduction twice in B gives
```
h_B/4 = −X^(s+u/2)/2 − X^(s+1)W2
      = X^(s−u/2+1)W − X^(s+1)W2.
```
It is integral, and its residue is in X^s D. The other factor `ell(4o/h_O)` has residue in X^(u−s)D. Their product vanishes, so the identical shear works.

For `1≤s<u/2−1` the guard really cannot be copied. Write `theta^u=−2V` in O, where `V≡1+theta^(u/2) mod 2`. Choose `o=V² theta^s`. Then `4o/h_O=theta^u=−2V`, so `L(o)=−(h_B/2)ell(V)`. The residue of `h_B/2` is X^(s+u/2), while the residue of ell(V) has constant 1, making the product **nonzero** in D. This is an explicit failure of the old shear, not a counterexample to the Smith list.

The proof imports the [marked overlap quotient and transition maps](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-markov-seam-and-truncation-tower.md), the [common physical slot](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/phase-window-common-physical-witness.md), and the [previous dyadic marked-kernel product](https://github.com/eliottcassidy2000/math/blob/e5a98ce41813f331187922c7f8d50ab6436353ee/research/absolute-shtuka-dyadic-transition-full-carry-smith-law.md). What matters is the product of the *retained* residues in the common quotient, not merely agreement of the two local Smith lists. This remains local arithmetic, not a global absolute shtuka construction.

## Independent exact check

Toeplitz elimination on F_a modulo p^128 agrees with the formula on all 215 shallow truncations for (p,a)=(2,6),(3,4),(5,2),(7,2). The replay refuses any undetected pivot. In particular it includes (2,4,9), where the shear veto above applies, as well as the proved (2,4,12). The small remaining dyadic interval needs a different integral change of coordinates or a proof of the determinantal ideals.

```js
function run(p,a,N){
 const P=BigInt(p),K=128n,M=P**K,q=p**a;
 const f=[];let c=1n;for(let i=1;i<=N;i++){c=c*BigInt(q-i+1)/BigInt(i);f.push(c);}
 const mat=Array.from({length:N},(_,i)=>Array.from({length:N},(_,j)=>i<j?0n:f[i-j]%M));
 const v=x=>{if(!x)return Number(K);let z=0;while(x%P===0n){x/=P;z++;}return z;};
 function inv(x){let a=x,b=M,u=1n,r=0n;while(b){let q=a/b;[a,b]=[b,a-q*b];[u,r]=[r,u-q*r];}return (u%M+M)%M;}
 const out=[];
 for(let k=0;k<N;k++){let h=Number(K),i0=-1,j0=-1;
  for(let i=k;i<N;i++)for(let j=k;j<N;j++){let w=v(mat[i][j]);if(w<h){h=w;i0=i;j0=j;}}
  if(i0<0)throw Error("precision");
  [mat[k],mat[i0]]=[mat[i0],mat[k]];
  for(let i=0;i<N;i++)[mat[i][k],mat[i][j0]]=[mat[i][j0],mat[i][k]];
  const d=P**BigInt(h),iv=inv(mat[k][k]/d);out.push(h);
  for(let i=k+1;i<N;i++){
   const t=mat[i][k]/d*iv%(M/d);
   for(let j=k+1;j<N;j++)mat[i][j]=(mat[i][j]-t*mat[k][j]%M+M)%M;mat[i][k]=0n;
  }
 }
 return out;
}
function projected(p,a,N){
 let b=1;while(b<a&&p**b<=N)b++;
 const o=[];
 for(let i=1;i<=b;i++){const e=(p-1)*p**(i-1),m=p**(i-1)-1,k=Math.floor((N-m)/e),r=N-m-e*k;
  for(let j=0;j<e;j++)o.push(k+b-i+Number(j<r));
 }
 return o.filter(x=>x>0).map(x=>x+a-b).sort((x,y)=>x-y);
}
let ncases=0;
for(const [p,a] of [[2,6],[3,4],[5,2],[7,2]])for(let n=1;n<p**a;n++){
 const x=run(p,a,n),y=projected(p,a,n);
 if(String(x)!==String(y))throw Error([p,a,n,x,y]);
 ncases++;
}
if(ncases!==215)throw Error("case count");
```
