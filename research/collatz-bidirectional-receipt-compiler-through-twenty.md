# A dyadic–ternary compiler for actual descent receipts in either direction

At horizon 20, the union of two finite certificates covers a periodic family of density **268314145/272097792 ≈ 98.60945%**. Every n≥25 in this family is either the source of a forward sequence ending at a smaller integer, or the target of an inverse-routed sequence starting at a smaller integer. Each individual sequence has at most 20 shortcut steps. The exact density refers to this deliberately restricted compiler, not all possible ≤20 proofs; it excludes general lateral merges. In a least-counterexample argument either certificate suffices. A standalone proof still attaches the smaller seed's receipt.

This brings together [the chronological dyadic wedge and its first-crossing cutoff](../05-knowledge/results/simplex_tournament_mod18_20261205/COLLATZ-ADAPTIVE-TOURNAMENT-WEDGE.md) and [the reverse-routed anchored receipt](collatz-anchored-wedge-arithmetic-cut-certificates.md). Instead of independent opinions about an orbit, the two address systems give logically sufficient certificates for the **same** seed. The only probabilistic-sounding word here, density, is a count of independent congruences by CRT.

## Reverse cylinders are ternary, not another binary approximation

In backward time there is always the even predecessor x→2x; the odd predecessor x→(2x−1)/3 is available exactly when integral. For an ordered word of length j with s odd predecessor moves, carry the affine map

    x = (2^j n − B) / 3^s.

On the even move B→2B and on the odd move B→2B+3^s. Just as in the dyadic direction, terminal integrality forces every prefix integral: prefix numerators are multiplied only by powers of two modulo the prefix's power of three. Integral odd predecessors are automatically odd. Thus one genuine ternary cylinder is read from

    2^j n ≡ B (mod 3^s).

Keep words only at their **first inverse coefficient crossing** 2^j<3^s. All prior steps have 2^i≥3^(s_i), so the normalized carry B/2^j is the sum of 3^(s_i)/2^(i+1) over the odd moves and is at most s/2. If n>s/2 lies in the cylinder, the terminal predecessor is a positive integer smaller than n. Every intermediate predecessor is positive because once a backward map has a nonpositive input, its outputs cannot become positive later. Reversing gives the claimed Collatz link from the smaller integer to the original n. The congruence classes themselves can overlap; dropping a class contained in any other known class is an exact ternary trie compression, not an estimate.

## Exact forward and reverse counts at horizon twenty

On the forward side let F_j(s) count length-j words with s odd steps that have never crossed the multiplicative descent line. Begin F_0(0)=1 and keep F_j(s)=F_(j−1)(s)+F_(j−1)(s−1) only when 3^s≥2^j. The surviving count is 27,328 of 1,048,576 at j=20. For any first forward crossing through horizon 20 the maximum possible nonretreat cap is 24, found by the cited ordered maximal-carry recurrence (each odd step is placed at its latest permissible position). Hence for n≥25 the complementary dyadic cylinders give actual forward descent, not just a negative slope. The first crossing is the only use of the cap; later paradoxical rises are irrelevant.

On the reverse side the compressed terminal trie has 767 disjoint ternary cylinders of mixed moduli, reaching depth 12. Their total measure is exactly 247889/531441. Through 20 steps the first inverse crossing has s≤12 because the preceding prefix sustained slope ≥1; thus n≥7 suffices for positivity, and n≥25 covers both sides. A smaller source can work for some smaller n too; no claim that the thresholds are optimal.

Being missed in both directions is the intersection of a dyadic and ternary cylinder union. Its density is the product

    (27328/1048576) · (1 − 247889/531441)
      = 3783647/272097792.

At any supplied n, membership gives a specific word at the marked integer. Forward instructions can be read from the dyadic guard; reverse instructions from the compressed ternary trie. They can feed the order-n tournament receipt without restarting at a different representative. This finite compiler does not cover the residual progression classes. The unresolved task is to enlarge it with meeting certificates and prove global coverage, not to interpret density as a proof for every n.

## Replay

All computations are exact integers within the enforced safe range. To enumerate accepted root classes, retain the least found depth for each exact class and prune a partial node only if a known proof at no later depth covers its whole cylinder. Finally delete finer classes covered by a coarser one. The forward count and CRT numerator are calculated separately.

```js

const assert=(x)=>{if(!x)throw Error("check")};
const gcd=(a,b)=>b?gcd(b,a%b):a;
const mod=(a,m)=>((a%m)+m)%m;
function inv(x,m){
 if(m===1)return 0;
 let a=x,b=m,s=1,t=0;while(b){let q=Math.floor(a/b);[a,b]=[b,a-q*b];[s,t]=[t,s-q*t];}
 assert(a===1);return mod(s,m);
}
// Build all first inverse slope-collision cylinders, retain the 
// shortest word for any exact cylinder. Delete sub-cylinders when a
// coarser accepted class already exists.
function census(T){
 const pow2=Array.from({length:T+1},(_,i)=>2**i),
       pow3=Array.from({length:T+1},(_,i)=>3**i);
 const I=Array.from({length:T+1},(_,j)=>Array.from({length:T+1},(_,s)=>inv(pow2[j],pow3[s])));
 let accepted=Array.from({length:T+1},()=>new Map()),vis=0;
 function dfs(j,s,B,word){
  vis++;const A=pow3[s],D=pow2[j],n=mod(B*I[j][s],A);assert(Number.isSafeInteger(B*I[j][s]));
  for(let h=0;h<=s;h++)if(accepted[h].has(n%pow3[h])&&accepted[h].get(n%pow3[h]).j<=j)return;
  if(D<A){
   const old=accepted[s].get(n);
   if(!old||old.j>j)accepted[s].set(n,{n,s,j,word,B});return;
  }
  if(j<T){dfs(j+1,s,2*B,word+"0");dfs(j+1,s+1,2*B+A,word+"1");}
 }
 dfs(0,0,0,"");
 let out=[];
 for(let s=0;s<=T;s++)for(const [a,item] of accepted[s]){
  let covered=false;for(let i=0;i<s;i++)if(accepted[i].has(a%pow3[i]))covered=true;
  if(!covered)out.push(item);
 }
 const h=Math.max(...out.map(a=>a.s)),den=pow3[h],num=out.reduce((u,v)=>u+pow3[h-v.s],0),g=gcd(num,den);
 return {T,h,num:num/g,den:den/g,classes:out.length,vis,out};
}
const all=[3,6,9,12,15,18,20].map(census);
console.log(all.map(({out,...a})=>a));

function fw(T){
 let m=[1n],den=1n;for(let j=1;j<=T;j++){const u=Array(j+1).fill(0n);den*=2n;
  for(let s=0;s<=j;s++)if(3n**BigInt(s)>=den)u[s]=(m[s]??0n)+(m[s-1]??0n);
  m=u;
 }
 return {miss:m.reduce((a,v)=>a+v,0n),den};
}
const a=fw(20),b=all.at(-1);
const miss=a.miss*BigInt(b.den-b.num),den=a.den*BigInt(b.den);
let A=1n,B=0n,cap=0n;
for(let s=1;;s++){B=3n*B+2n**BigInt(A.toString(2).length-1);A*=3n;const j=A.toString(2).length;if(j>20)break;
 const c=B/(2n**BigInt(j)-A);if(c>cap)cap=c;
}
console.log({forwardMiss:String(a.miss),forwardDen:String(a.den),jointyes:String(den-miss),jointden:String(den),cap:String(cap),density:Number(den-miss)/Number(den)});
```
