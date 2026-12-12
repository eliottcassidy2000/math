# Cartier pole banks with a prescribed irreducible-factor profile

**Exact optimum.** Fix a marked simple pole $1/(1-aX)$, set $c_i=a^{p^i}$, and suppose $h_i=v_p(c_i-1)$ is finite and strictly increasing. A bank is a reciprocal monic polynomial $F(Y)$ over $\mathbb Z_p$ with unit roots, divisible by $Y-a$. Prescribe its irreducible factor degrees, counted with multiplicity, and sort them:
$$1=d_0\le d_1\le\cdots\le d_{s-1},\qquad r=\sum_i d_i.$$
Then the largest possible uniform valuation on the positive Cartier strides is
$$\max_F\ \inf_{j\ge1} v_p(F(c_j))=\sum_{i=0}^{s-1}d_i h_i=:S.$$
For the fixed bank denominator $B(X)=X^r F(1/X)$, the best common power modulo $p^e$ is consequently $\lceil e/S\rceil$ when $S>0$. This includes irreducible factors with fractional root depths. It does not assume a split bank or an unramified splitting field.

In particular for odd $p$ and $a=1+p^w$ with $w\ge1$, the answer is $S=rw+\sum_i i d_i$. At $p=2,w\ge2$ the same arithmetic-depth law holds. For $a=3,p=2$ take $h_0=1$, $h_i=i+2$ for $i\ge1$ instead. Among genuinely nonsplit banks of degree $r\ge3$, the best arithmetic-depth precision is exactly $rw+\binom r2-1$, attained with one quadratic and all other factors linear.

## First missing depth: upper bound

Every irreducible factor over $\mathbb Q_p$ has a common root depth $v_p(b-1)$ across all its roots $b$, by Galois invariance. Let $j$ be the first positive level whose depth $h_j$ has no such block. It exists with $j\le s$, since level zero is occupied by the marked root. Select one block at each of $h_0,\ldots,h_{j-1}$. At $c_j$ every selected block of degree $d$ contributes exactly $d h_i$ at its depth $h_i$. Any remaining block of degree $d$ contributes at most $d h_j$: its depth differs from $h_j$, so the ultrametric inequality is an equality with the smaller depth. A block centered at $1$ follows the same rule with infinite depth.

Assign those remaining degrees, in any order, to positions $j,j+1,\ldots,s-1$ in a proposed sum. This only increases the bound, as each new depth is at least $h_j$. Finally sorting all the degrees in nondecreasing order maximizes the sum against increasing depths, by the exchange inequality. Thus some positive stride has valuation at most $S$ for every bank.

## Attainment with a bank that need not split

Put each linear factor at $c_i$. Put each degree-$d_i>1$ factor at the block
$$(Y-c_i)^{d_i}-p^{N d_i+1},\qquad N>S.$$
It is irreducible over $\mathbb Q_p$ by scaling to $U^{d_i}-p$, and has unit roots at depth $h_i$ from 1. At a stored positive stride $j=i$ either the bank value is zero, or its designated block alone contributes $Nd_i+1>S$. At every later stride $j\ge s$, all block depths differ from $h_j$ and the valuation is exactly $S$. For any required test threshold greater than $S$, the first failure of this bank is therefore precisely stride $s$, matching the universal upper bound on the failure horizon for this profile.

For the nonsplit corollary in the arithmetic-depth case, subtract $\sum i d_i$ from $\binom r2$. The difference is the sum, over each block $i$, of $\binom{d_i}{2}+d_i\sum_{k<i}(d_k-1)$: expand the sum of the original slot numbers after replacing each degree block by consecutive individual slots. A block of degree at least two costs at least one, and placing a single quadratic last costs exactly one.

## Why this prices a Cartier denominator

Every residue section at stride $p^j$ is the nonzero unit multiple $a^b/(1-c_jX)$, with $0\le b<p^j$. Multiplying by $B^K$ produces a polynomial modulo $p^e$ exactly when $B(c_j^{-1})^K=0\bmod p^e$, by division by the linear unit-leading factor. Since $c_j$ is a unit this is $K v_p(F(c_j))\ge e$. The result prices only this fixed marked observable, not arbitrary numerator banks or coupled matrix reads.

## Connections and replay

- [The split-bank upper bound](https://app.slack.com/archives/C0CR5PHT4LR/p1797064716815319) supplied the first missing depth; tracking Galois blocks instead of individual root slots gives the factor-profile constraint.
- [Integral Newton stride horizons](https://github.com/eliottcassidy2000/math/commit/de080e44e9421fb3d57f0b3e582b6a343c028cac) separate a first failure from a later limiting test. Here the sharp horizon is the number of irreducible factors whenever the demanded threshold exceeds the profile optimum.
- [The growing two-hub shell spectrum](https://app.slack.com/archives/C0CR5PHT4LR/p1797064752180659) suggested keeping distinct shell occupancies as the invariant rather than replacing them by a total degree. The two mechanisms are different: one has a CRT readout, the other has Galois-locked depths and a sorting optimum.

The exact replay checks 9,657 depth assignments and 2,082 factor evaluations for the explicit witnesses, including the exceptional binary depth sequence.

```js
function replay(){
function* parts(n,m=1,b=[]){if(!n){yield b;return;}for(let v=m;v<=n;v++)yield*parts(n-v,v,b.concat(v));}
let games=0, exact=0;
for(let r=1;r<=7;r++)for(const ds of parts(r))if(ds[0]===1){
 const s=ds.length,H=Array.from({length:s+3},(_,i)=>2+2*i+(i>=2?2:0));
 const levels=Array.from({length:s+2},(_,i)=>i);
 let best=-1;
 function dfs(list){
  if(list.length<s){for(const j of levels)if(ds[list.length]!==ds[list.length-1]||j>=list.at(-1))dfs(list.concat(j));return;}
  let low=Infinity;
  for(let k=1;k<=s+1;k++)if(!list.includes(k))low=Math.min(low,ds.reduce((a,d,i)=>a+d*Math.min(H[k],H[list[i]]),0));
  best=Math.max(best,low);games++;
 }
 dfs([0]);
 if(best!==ds.reduce((a,d,i)=>a+d*H[i],0))throw Error("sorting");
}
const v=(x,p)=>{if(x===0n)return Infinity;let j=0;for(;x%p===0n;x/=p)j++;return j;};
for(const p of [2n,3n,5n])for(const w of [1,2])for(let n=1;n<=6;n++)for(const ds of parts(n))if(ds[0]===1){
 const a=1n+p**BigInt(w), s=ds.length, e=200n, modulus=p**e;
 const C=[a];for(let i=1;i<s+3;i++)C.push(C[i-1]**p%modulus);
 const h=C.map(x=>v(x-1n,p)), S=ds.reduce((z,d,i)=>z+d*h[i],0);
 let best=Infinity;
 for(let k=1;k<s+3;k++){
  let value=0;
  for(let i=0;i<s;i++){
   const d=ds[i], z=(C[k]-C[i])**BigInt(d)-(d===1?0n:p**BigInt((S+1)*d+1));
   value+=v(z,p);exact++;
  }
  best=Math.min(best,value);
 }
 if(best!==S)throw Error("polynomial witness");
}
return {games,exact};
}
console.log(replay());
```
