# Two Paley shores: the full symmetry tower and a prime path-count sieve

This extends [Euler's folded mirror count](https://github.com/eliottcassidy2000/math/blob/13e7c819cbbae4cfce5ab1195125de79c885e67d/research/euler-chan-pak-two-orbit-self-converse-path-orbits.md). For prime p≡3 mod 4, take two identical Paley shores A,B on F_p. Specify the cross arcs by A_i→B_j iff j−i lies in a nonempty proper set S. Let d be the size of the stabilizer of S under affine maps x↦ax+c with a a nonzero square.

## Full symmetry and actual automorphism groups

The shore outdegrees (p−1)/2+|S| and (p−1)/2+p−|S| differ. Thus any automorphism preserves both shores. By [Carlitz's permutation theorem](https://doi.org/10.2307/2034798), the restriction to each Paley shore is affine with square multiplier. If the respective maps are i↦ai+b and j↦a'j+e, testing fixed j−i and varying i forces a'=a: otherwise S would be invariant under every translation, contrary to being proper and nonempty. The remaining condition is exactly aS+e−b=S.

The affine stabilizer has no nontrivial pure translation, so it injects into the cyclic square multipliers. Hence it is cyclic of odd order d, and, if d>1, has a common fixed center. Shifting the B-coordinate to put that center at zero reduces the action to simultaneous translations and simultaneous multiplications. If d=1 the same statement is automatic. Therefore the full automorphism group of the tournament is C_p⋊C_d (just C_p for d=1).

The converse map α(A_i)=B_(−i), α(B_i)=A_(−i) works in any of these coordinates. It negates simultaneous translations and commutes with simultaneous multipliers in the centered coordinates. Every anti-isomorphism belongs to its coset, so the group of automorphisms and anti-isomorphisms together is C_p⋊C_(2d), not a direct product by a parity flag.

For any nontrivial divisor e of p−1, the abstract group's next actual automorphism group is Aut(C_p⋊C_e) ≅ AGL₁(p). In a presentation yxy⁻¹=x^λ with λ of order e, the unique Sylow p-subgroup forces x↦x^a; writing y↦x^b y^k, the relation forces k=1 mod e. All p(p−1) remaining choices work, since e>1 and 1+λ+⋯+λ^(e−1)=0. They give the affine group under composition. For e=p−1 the group is centerless, and equality of orders then shows that every automorphism is inner. Thus the signed symmetry group always reaches a complete group in at most one step. The unsigned group does too if d>1, but need not if d=1.

## Prime sieve and mirror orbits

Let H be the total number of directed Hamilton paths. The ordinary automorphism action on paths is free, so pd divides H. In fact H≥p²: rotate a Hamilton path in each shore separately, and concatenate A then B in p|S| ways or B then A in p(p−|S|) ways. Consequently if H/p is prime, then d=1, because d≤(p−1)/2 and H/(pd)>1. Equivalently no nontrivial square-affine symmetry of S can produce a prime quotient in this family.

Let F count paths fixed by α followed by reversal. In the signed action the only elements outside the ordinary automorphism group that can fix a path are involutions: their squares are ordinary automorphisms and act freely. In centered coordinates these are the p reflections, all conjugate. Burnside gives (H+pF)/(2pd) full signed path orbits. The number of ordinary path orbits fixed by reversal with α is F/d, by subtracting the ordinary orbit count H/(pd) from twice the signed orbit count. This recovers Euler's rotation-only result when d=1 and gives a smaller quotient when d>1.

For p=7 the census checks every one of the 126 proper nonempty cross sets. For S={0,1}, d=1: the tournament really has no extra ordinary symmetry beyond C₇, whose actual tower has group types C₇→C₆→C₂→1. Including converse produces D₁₄, which instead reaches the complete group AGL₁(7) at once. For S={0}, d=3: 3,117 mirror-fixed paths give only 1,039 fixed classes under the full ordinary symmetry, and 113,148 classes after allowing converse. The two modes of recording symmetry change the tower without changing the underlying directed paths. This is a restriction on a Chan–Pak construction family, not a proof of the conjecture or of the general no-loop statement.

## Standalone replay

```js
const p=7,R=[1,2,4],mod=x=>(x+p*10)%p, inS=(s,x)=>s>>mod(x)&1;
const tally={}, aff=R.flatMap(a=>Array.from({length:p},(_,b)=>[a,b])); 
for(let s=1;s<127;s++){
 let d=aff.filter(([a,b])=>Array.from({length:p},(_,x)=>inS(s,a*x+b)===inS(s,x)).every(Boolean)).length;
 let n=0,k=s.toString(2).replace(/0/g,'').length;
 for(const [a,b] of aff)for(const [c,e] of aff){
  let ok=true;for(let i=0;i<p&&ok;i++)for(let j=0;j<p;j++)
   if(inS(s,j-i)!==inS(s,c*j+e-a*i-b)){ok=false;break;}
  n+=+ok;
 }
 if(n!==p*d)throw Error("full group");(tally[k]??={1:0,3:0})[d]++;
}
console.log(tally);
```

```js
const R=[1,2,4], mod=x=>(x+70)%7, q=7, n=14;const all=(1<<n)-1;
function counts(S){
 const arc=(i,j)=>{if(i===j)return false;const d=mod(j%q-i%q);if((i<q)===(j<q))return R.includes(d);
  return i<q?!!(S>>d&1):!(S>>mod(-d)&1);};
 const M=new Uint32Array((all+1)*n),F=new Uint32Array((1<<q)*n), al=i=>(i<q?q:0)+mod(-i%q),
 pair=i=>1<<Math.min(i,al(i));
 for(let i=0;i<n;i++){M[(1<<i)*n+i]=1;F[pair(i)*n+i]=1;}
 function run(A,top,bit){for(let m=1;m<=top;m++)for(let i=0;i<n;i++){
  let c=A[m*n+i];if(c)for(let j=0;j<n;j++)if(!(m&bit(j))&&arc(i,j))A[(m|bit(j))*n+j]+=c;
 }}
 run(M,all,i=>1<<i);run(F,127,pair);
 let H=0,Y=0;for(let i=0;i<n;i++){H+=M[all*n+i];if(arc(i,al(i)))Y+=F[127*n+i];}return [H,Y];
}
for(const s of [1,3,22,23]){const [H,F]=counts(s),d=s===3?1:3;console.log([s,H,F,F/d,(H+7*F)/(14*d)]);}
```
