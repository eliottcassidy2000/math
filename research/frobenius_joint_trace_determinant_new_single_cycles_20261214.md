# Trace and determinant together can name cycles that neither mark names alone

Let q=p^u and D=Em, where E is a power of p and p does not divide m. Use the normal-basis cyclic module R=F_q[z]/(z^D−1), with Frobenius given by z. Consider coordinate banks invariant under Frobenius and under changes of the normal generator preserving **both** its trace and the determinant line of the frame. This concerns coordinate selection, not descent of the unmarked projective chart.

Put f₀=z−1 and factor z^m−1=∏ fᵢ into distinct irreducibles of degrees dᵢ. For point a let h=(z^D−1)/gcd(a,z^D−1)=∏ fᵢ^{bᵢ}, the annihilator polynomial, and put ε=2 for q odd and D even, ε=1 otherwise.

**Exact extra splitting.** Within a trace-normalized atom, retaining determinant splits that atom into (q−1)/ε equal parts if every nontrace factor has bᵢ>0; otherwise it does not split at all. In particular the trace factor can be absent without killing the determinant mark. Assume m>1. A single Frobenius cycle that is selectable jointly but not selectable with just the trace mark occurs exactly in these cases:

| Base and tame degree | Annihilator exponents |
| --- | --- |
| q=4, m=3 | b₀=0 or 1, both nontrace exponents 1 |
| q odd, q≥5, m=2 | b₀=0 or 1 and b₁=1; also (b₀,b₁)=(2,1) or (0,2) or (1,2) if q=p and 2≤E |

These cycles are also not selectable with just the determinant mark. The exponent b₀ describes support of the coordinate point, not the trace of the chosen normal generator. For E>1, even b₀=1 need not give a nonzero field trace at that point.

## Why the disappearance rule changes

Use the cyclic module as in the [basis-blind gcd atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/68025f7303751de4481b4ce781969a3023181304/cards/marked-ray-escape/frobenius-necklace-normal-basis-change-orbits.md); the additive cyclicity is the [classical normal basis theorem](https://doi.org/10.1112/S0024610702003782). On the unit subgroup U₀={v∈R* : v(1)=1}, determinant is the product over nontrace primary factors of Norm(v mod fᵢ)^E. This uses the successive primary graded quotients, so is valid in wild degree as well. With m>1 it is onto F_q*, by the norm from any one nontrace factor and gcd(E,q−1)=1. Adding Frobenius permits exactly the order-ε sign subgroup in determinant; z(1)=1. The stabilizer of a in U₀ is the congruence v≡1 mod h with v(1)=1. A missing nontrace factor can absorb arbitrary determinant, but a missing trace factor cannot: its residue is already fixed to 1. If all nontrace factors are active, the stabilizer's determinant is trivial. The orbit index gives the stated split. Equivalently the trace-only atom size is
    q^max(0,b₀−1) ∏_{i>0,bᵢ>0} [(q^{dᵢ}−1)q^{dᵢ(bᵢ−1)}],
and the joint atom size divides that number by the splitting index. For m=1 determinant is redundant on U₀.

## Classification of newly selectable cycles

Extra splitting requires all nontrace factors active and (q−1)/ε>1. The tame part of the Frobenius period is then m, since all the nontrivial m-th roots participate. The tame part of the joint atom size is
    T = ε/(q−1) ∏_{i>0}(q^{dᵢ}−1) ≥ ε(q−1)^{m−2}.
For q≥3 and m≥5 this strictly exceeds m; for m=4, q is odd and ε=2, again strict. For m=3 the only possibility with nontrivial splitting is q=4; there both nontrace factors are linear and T=3. For m=2, q is odd, ε=2, and the sole nontrace factor is linear, giving T=2. (In particular q=3 has index one.) These are the only possibilities for T=m.

In those possibilities all factors are linear. Writing B=max bᵢ≥1 and S=Σᵢ max(0,bᵢ−1), the wild parts of the atom size and the Frobenius period are p^{uS} and p^{ceil(log_p B)}. Indeed on a block z=λ+nilpotent, so p-power iteration multiplies the order of nilpotent vanishing by p until it reaches bᵢ. A cycle is one whole atom iff these powers agree. If q=4, B≥2 implies 2(B−1)>ceil(log₂ B), so B=1. If q is odd, B≥3 implies B−1>ceil(log_p B); at B=2 equality requires u=1 and exactly one exponent equal to 2. B=1 always works. This proves the table. The earlier [determinant-only calculation](https://github.com/eliottcassidy2000/math/blob/a4e0b2fa33f9898a0163d4bf7a67ae10645e8bbf/research/frobenius_determinant_mark_vs_trace_normal_basis_gcd_atoms.md) rules out new determinant-only single cycles in mixed degree. Here one can also check directly that when b₀=0 the determinant-only compensator is the missing trace slot, and when b₀>0 the determinant-only atoms are q−1 times bigger.

For example, over F₆₄/F₄ the joint marks select **12 individual three-cycles** that neither mark alone selects: 3 in support (0,1,1), 9 in support (1,1,1). Over F₂₅/F₅ they select **10 individual two-cycles**, with the split 2+8. Over F₄₀₉₆/F₄ the count of new single cycles is still 12, all of tame period three, not six. These are counts of cycles, not necessarily new feasible bank sizes when one can trade between different strata; see the separate [trace size decoder](https://github.com/eliottcassidy2000/math/blob/608d25dd25a38a4d2ffd77a1655016ed1a711502/research/projective_prime_degree_basis_trace_size_support_all_fields_20261214.md).

**Archive dictionary.** The [crown page holonomy](https://github.com/eliottcassidy2000/each-problem/blob/66887bd87ff786380d59cf77a18f04fcbf3f72bd/erdos-600/crown-page-holonomy-exact-counts.md) is another setting in which changing a local frame and retaining a shared return are distinct operations. Here there is an exact compensator test before calling an additional mark useful: restrict the remaining stabilizer to the old mark's kernel, then measure its image on the new mark. The finite cyclic-module classification supplies no absolute-shtuka gluing.

## Replay

The following partitions 5,597 actual cyclic words by direct multiplication with the marked group, finds each word's period by rotation, and compares group orbit sizes with the formula. It tests split cases; the proof includes nonsplit ones.

```js
function check(q,D,roots,p){
 const add=(x,y)=>q===4?x^y:(x+y)%q, neg=x=>q===4?x:(q-x)%q;
 const mul=(x,y)=>{if(q!==4)return x*y%q;let z=0;for(;y;y>>=1){if(y&1)z^=x;x<<=1;if(x&4)x^=7;}return z;};
 const pow=(x,k)=>{let z=1;while(k-->0)z=mul(z,x);return z;};
 let E=1,M=D;while(M%p===0){M/=p;E*=p;}
 const N=q**D,epsilon=q%2&&D%2===0?2:1;
 const words=Array.from({length:N},(_,n)=>Array.from({length:D},(_,i)=>Math.floor(n/q**i)%q));
 const bin=(n,k)=>{let a=1;for(let j=1;j<=k;j++)a=a*(n-j+1)/j;return a;};
 const vals=words.map(w=>roots.map(r=>{
  for(let k=0;k<E;k++){
   let s=0;for(let i=k;i<D;i++)for(let n=0;n<bin(i,k)%p;n++)s=add(s,mul(w[i],pow(r,i-k)));
   if(s)return E-k;
  }return 0;
 }));
 const group=words.filter((w,n)=>{if(vals[n].some(x=>x!==E))return false;
  const ev=roots.map(r=>w.reduceRight((a,b)=>add(mul(a,r),b),0));
  const d=pow(ev.reduce(mul,1),E);
  return ev[0]===1&&(d===1||epsilon===2&&d===neg(1));
 });
 const seen=new Set(),fresh={};
 for(let n=0;n<N;n++){
  if(seen.has(n))continue;
  const b=vals[n],w=words[n],full=b.slice(1).every(Boolean);
  const trace=q**Math.max(0,b[0]-1)*b.slice(1).reduce((a,t)=>a*(t?(q-1)*q**(t-1):1),1);
  const atom=trace/(full?(q-1)/epsilon:1);
  const O=new Set();
  for(const u of group){
   const c=Array(D).fill(0);
   for(let i=0;i<D;i++)if(w[i])for(let j=0;j<D;j++)c[(i+j)%D]=add(c[(i+j)%D],mul(w[i],u[j]));
   O.add(c.reduceRight((a,v)=>a*q+v,0));
  }
  if(O.size!==atom||!O.has(n)||[...O].some(x=>seen.has(x)))throw Error("atom");
  for(const x of O)seen.add(x);
  let period=1;while(w.some((x,i)=>x!==w[(i+period)%D]))period++;
  if(O.size===period&&trace>period){const k=b.join("");fresh[k]=(fresh[k]??0)+1;}
 }
 return [q,D,N,fresh];
}
const out=[check(3,2,[1,2],3),check(3,6,[1,2],3),check(4,3,[1,2,3],2),check(4,6,[1,2,3],2),check(5,2,[1,4],5),check(5,4,[1,4,2,3],5),check(7,2,[1,6],7)];
console.log(JSON.stringify(out));
if(JSON.stringify(out)!=='[[3,2,9,{}],[3,6,729,{}],[4,3,64,{"111":9,"011":3}],[4,6,4096,{"111":9,"011":3}],[5,2,25,{"11":8,"01":2}],[5,4,625,{}],[7,2,49,{"11":18,"01":3}]]') throw Error("new singleton counts");
```
