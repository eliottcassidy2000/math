# A dense witness and a scarce witness raise the Rule 30 Hamilton-growth coefficient

2026-12-12. Use the ordinary Hamiltonian-path count \(H_t\) of the literal single-seed two-wing Rule 30 tournament on \(-t,\ldots,t\). Building on [Littlewood’s short-rim-run argument](https://github.com/eliottcassidy2000/math/commit/a7e3671f4f4fb259215d57a5c663fc5a477649cc), we improve its all-row coefficient to
\[
 \liminf_{t\to\infty}\frac{\log_2 H_t}{\sqrt t\log_2 t}\ \ge\ \frac92.
\]
The previous coefficient was \(2+1/\sqrt2\). The improvement does not require shorter runs or additional information about the center column.

## Construction

Write the rim columns \(B_s(a)=R_s(s-a)\) and \(A_s(b)=R_s(-s+b)\), with the cross-edge orientation forward from negative to positive when the cell is 1. For a small negative anchor \(-a\), a 1 followed by a 0 in \(B_s(a)\) at two strictly larger indices yields a directed triangle with the two corresponding positive vertices. For a small positive anchor \(+b\) the same ordering of a 1 and a 0 in \(A_s(b)\) similarly gives a triangle with two large negative vertices. This is Littlewood’s disjoint two-bank geometry.

The improvement: pick the **majority** bit in a central interval of each chosen temporal column. One witness per anchor then has linearly many possibilities. Choose each opposite-bit witness from the early side if the majority is 0, or the late side if the majority is 1. In both cases the 1 precedes the 0. Allocate these scarce witnesses for *all* anchors in a bank before assigning any central witnesses. The central candidates can overlap other anchors’ sets, but they have order-\(t\) size and only order-\(\sqrt t\) vertices are used.

Fix \(c_R<2\) and \(c_L<1\), positive, and take \(k_R=\lfloor c_R\sqrt t\rfloor,\ k_L=\lfloor c_L\sqrt t\rfloor\). Let \(M=\max(k_R,2k_L+2)\), and use only witness time indices \(M+1,\ldots,t\). Choose \(\beta>0\) sufficiently small that \(c_R^2<4(1-\beta)\) and \(c_L^2<1-\beta\).

**Right bank.** Use the \(k_R\) small negative anchors indexed by \(a=1,\ldots,k_R\). The center interval has length \(\beta(t-M)+O(1)\), with two equally long outside intervals. Littlewood’s constant-run bound says each block of \(\lceil a/2\rceil+1\le(a+3)/2\) times contains both bits. Thus the required outside bit has at least \((1-\beta)(t-M)/(a+3)-O(1)\) candidates. Allocate outside witnesses in decreasing \(a\), subtracting at most \(k_R-a\). Since \((a+3)(k_R-a)\le k_R^2/4+O(k_R)\), uniformly there remain \(\Omega(t/(a+3))\) candidates. The majority in the center has at least half the center sites, so after all earlier outside and center selections there remain \(\Omega(t)\) choices there for each anchor.

**Left bank.** For each \(j=1,\ldots,k_L\), partition the witness run into blocks of \(w=j+1\) times. Littlewood’s joint-run bound says each block is mixed in at least one of the two columns \(b=2j+1,2j+2\). Fix the column mixed in more blocks (arbitrary in a tie). Let \(N_j\ge(t-M)/(2w)-1\) be its number of mixed blocks. Use the first and last \(\lfloor(1-\beta)N_j/2\rfloor\) of these blocks as the outside banks. Take the full time interval spanning all intervening mixed blocks as the center. Its length is at least \(\beta N_jw=\Omega(t)\) uniformly; its majority bit therefore has linearly many positions. The outside bit on the required side has at least \((1-\beta)(t-M)/(4w)-O(1)\) positions. Allocate those scarce witnesses in decreasing \(j\) before assigning the central ones. Now only \(k_L-j\), not \(2(k_L-j)\), positions may have been used. Since \(w(k_L-j)\le(k_L+1)^2/4\), there remain \(\Omega(t/w)\) choices for the outside witness and \(\Omega(t)\) for the center witness.

Every triangle union uniquely recovers all selected witnesses (distinct columns within each bank, all witnesses beyond \(M\), and a fixed majority decision for each anchor). The two banks do not touch. By the [odd-cycle expansion](https://arxiv.org/abs/2307.05569), each collection contributes \(2^{k_R+k_L}\) to \(H_t\), and all other contributions are nonnegative. Even discarding that factor, the number of collections has binary logarithm at least
\[
 2(k_R+k_L)\log_2 t-\log_2((k_R+3)!)-\log_2((k_L+1)!)-O(k_R+k_L)
 =\tfrac32(c_R+c_L)\sqrt t\log_2 t-O(\sqrt t).
\]
Let \(c_R\uparrow2,\ c_L\uparrow1\). This is a lower bound at every sufficiently large row and not an asymptotic equality or a solution to the exact Chan–Pak spectrum.

## Finite checks of the allocation

With \(c_R=1.8,\ c_L=0.9,\ \beta=0.1\), directly generate the two rim registers. For each anchor, subtract the full worst-case occupation from the exact two candidate sizes. At \(t=16{,}384\) the product count (including the odd-cycle weights) gives \(\log_2H_t>7406\); at \(t=65{,}536\) it gives \(\log_2H_t>17973\). The following replay computes the minima, and then sums base-two logarithms of the positive integer factors for reporting. The proof does not depend on these rows.

~~~js
const ts=[16384,65536],BETA=.1;let ans=[];
for(const t of ts){let kr=Math.floor(1.8*Math.sqrt(t)),kl=Math.floor(.9*Math.sqrt(t)),m=Math.max(kr,2*kl+2),W=m+1;
let a=new Uint8Array(W),b=new Uint8Array(W),AA=Array.from({length:W},()=>new Uint8Array(t+1)),BB=Array.from({length:W},()=>new Uint8Array(t+1));a[0]=b[0]=1;
for(let s=0;s<=t;s++){for(let i=W-1;i>=0;i--){AA[i][s]=a[i];BB[i][s]=b[i];if(i){a[i]=(a[i-2]??0)^((a[i-1]??0)|a[i]);b[i]=b[i]^((b[i-1]??0)|(b[i-2]??0));}}}
function banks(flag,K){let minSp=Infinity,minDn=Infinity,logs=0;const lo=m+1,T=t-m;const m1=lo+Math.floor((1-BETA)*T/2), m2=lo+Math.ceil((1+BETA)*T/2)-1;for(let j=K;j>0;j--){let seq=BB[j],l=m1,r=m2;if(flag){let w=j+1,z=2*j+1,which=Array.from({length:2},()=>[]);for(let k=lo;k+w-1<=t;k+=w){for(let x=0;x<2;x++){let u=AA[z+x],mixed=false;for(let s=k+1;s<k+w;s++)if(u[s]!==u[k]){mixed=true;break}if(mixed)which[x].push(k)}}let p=Number(which[1].length>which[0].length),Q=which[p],f=Math.floor((1-BETA)*Q.length/2);seq=AA[z+p];l=Q[f];r=Q[Q.length-f-1]+w-1;}
let cnt=0;for(let s=l;s<=r;s++)cnt+=seq[s];let v=+(2*cnt>=r-l+1);let dn=v?cnt:r-l+1-cnt, sp=0;if(v){for(let s=r+1;s<=t;s++)sp+=Number(!seq[s]);}else{for(let s=lo;s<l;s++)sp+=seq[s];}
sp-=K-j;dn-=2*K-1;if(sp<1||dn<1)throw Error("bad "+[t,j,sp,dn]);minSp=Math.min(minSp,sp);minDn=Math.min(minDn,dn);logs+=Math.log2(sp*dn)+1;
}return [K,minSp,minDn,logs];}
ans.push([t,banks(0,kr),banks(1,kl)]);
}return ans;
~~~
