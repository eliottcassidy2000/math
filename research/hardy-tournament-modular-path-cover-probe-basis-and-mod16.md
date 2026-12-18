# A complete set of Hamilton-path probes for tournament modules

For a tournament U let P_r(U) count unordered covers of all its vertices by r nonempty directed paths, with singleton paths allowed. Put P₁(U)=H(U). Substituting U and V at one marked vertex gives the same Hamilton-path count modulo M in **every** exterior tournament if and only if, for every r,

    M divides r!(r−1)! [P_r(U)−P_r(V)].

Only finitely many r carry information at a fixed modulus. This strengthens the [modulo-eight module register](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/rule30-module-hamilton-mod8-proper-cycle-register.md) by giving necessary as well as sufficient reads, with explicit small exterior observers.

## Why every entry can be isolated

The exact path expansion for a marked exterior T is Σ A_r(T) r! P_r(U). Here A_r counts arrangements of the named exterior vertices and r ordered nonempty visits to the module. Between successive visits there is a nonempty exterior excursion. Permuting the r−1 internal excursions preserves every required arc (all external arcs see the module identically), so (r−1)! divides A_r. This proves sufficiency.

For the reverse, at a marked portal create r−1 exterior pairs (xᵢ,yᵢ). Orient portal→xᵢ and yᵢ→portal. Across the shores orient xᵢ→yⱼ exactly when i=j; within each shore choose any tournament. Any excursion must have at least two vertices, starting on the x shore and ending on the y shore. Hence no path in this exterior can make more than r module visits. At r visits each excursion must be just a matched pair, and no exterior vertex remains before the first or after the last visit. Thus A_r=(r−1)! exactly, coming from all permutations of the pairs. The single-portal exterior starts the induction, then successive paired exteriors recover each stated divisibility after the terms at lower r have canceled. An observer for r uses 2r−1 vertices before substitution. These are actual tournaments, not freely chosen formal coefficient rows.

## Modulo 16: only two reads for equal-size modules

The general criterion stops at r=3 and initially asks for H mod 16, P₂ mod 8, P₃ mod 4. For equal module sizes k, the third read is redundant:

    P₃(U)−S(k,3) ≡ [k odd] (P₂(U)−S(k,2))  (mod 4),

where S denotes Stirling numbers of the second kind. In an unordered r-partition multiply the Hamilton-path counts of its parts. The [Grinberg–Stanley mod-four formula](https://arxiv.org/abs/2307.05569) gives 1 plus twice the number of odd directed cycles lying inside the parts, mod four. For an odd directed cycle of length l≥3, contracting its vertex set counts S(k−l+1,r) partitions that keep that cycle in a part. For r=2 this Stirling number is odd precisely for l<k. For r=3 it is odd precisely when k−l+1 is odd and at least 3, by the Stirling recurrence. Since l is odd, this is exactly the same set of proper odd cycles if k is odd, and none if k is even. This proves the dependency.

Six vertices are the first equal-size example where exact internal H and *all* mod-eight exterior reads agree but a mod-sixteen read separates. Use masks 24 and 81 with the lexicographic edge convention: bit one orients i→j for i<j. Both have H=23; P₂=125 and 113 so agree mod 4 but differ mod 8. P₃ is 162 and 150. The directed triangle observer gives 319 versus 295, agreeing mod 8 but differing by 8 mod 16. The replay checks all labeled smaller tournaments.

```js
function profile(n,z){const N=1<<n;const A=Array(n).fill(0);for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){if(z&1)A[i]|=1<<j;else A[j]|=1<<i;z>>=1;}
 const L=Array.from({length:N},()=>new Uint32Array(n)),H=new Uint32Array(N);H[0]=1;
 for(let s=1;s<N;s++)for(let j=0;j<n;j++)if(s>>j&1){const m=s^(1<<j);if(!m)L[s][j]=1;else for(let i=0;i<n;i++)if(A[i]>>j&1)L[s][j]+=L[m][i];H[s]+=L[s][j];}
 const R=Array.from({length:4},()=>new Uint32Array(N));R[0][0]=1;R[1].set(H);R[1][0]=0;
 for(let r=2;r<=3;r++)for(let s=1;s<N;s++){const b=s&-s;for(let q=s;q;q=(q-1)&s)if(q&b)R[r][s]+=H[q]*R[r-1][s^q];}
 return [H[N-1],R[2][N-1],R[3][N-1]];}
const mod=(a,m)=>(a%m+m)%m;
for(let n=2;n<=6;n++){
 const S2=2**(n-1)-1,S3=(3**n-3*2**n+3)/6,M=new Map();let alias=false;
 for(let z=0;z<2**(n*(n-1)/2);z++){
  const [h,p,q]=profile(n,z);
  if(mod(q-S3-(n%2?p-S2:0),4))throw Error("P3 dependency");
  const i=h+":"+(p%4),v=p%8;if(M.has(i)&&M.get(i)!==v)alias=true;M.set(i,v);
 }
 if(alias!==(n===6))throw Error("first alias");
}
const A=profile(6,24),B=profile(6,81);
if(JSON.stringify([A,B])!=="[[23,125,162],[23,113,150]]")throw Error("witness");
console.log({A,B,triangle:[A,B].map(([h,p])=>3*h+2*p)});
```

This is an exact substitution dictionary for the tournament module itself. It neither changes the Rule 30 time row nor proves a Chan–Pak density statement.
