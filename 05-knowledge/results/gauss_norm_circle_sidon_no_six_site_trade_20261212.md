# The norm circle also resists small trades toward a balanced 32-probe bank

At 22 core labels the fixed binary sibling/two-error bracket is still 32 or 33. A 32-probe bank would give a 33-point Sidon set in the additive F₂^10 whose sum belongs to itself. The norm circle of size 33 is Sidon, but its sum is zero and zero is *not* on it. **No substitution of up to six sites produces any different 33-point Sidon set**, balanced or not, from this circle. This addresses the full norm-circle seed, not the [Gold graph or Chen punctures](https://github.com/eliottcassidy2000/math/commit/582c94c907777d1a9dc4e5160ce2fec98f385aeb), and is not a global nonexistence result.

## One outside point: the exact trace census

Put q=32 and U={a in F_(q²): N(a)=1}. For x not in U and a in U, let s=x+a. Since s is nonzero, a pair of circle points sums to s exactly when the quadratic with those roots has sum s and product s^(1−q). Dividing its roots by s gives the equation z²+z=1/N(s). Its absolute F_q trace must be 1: in that case the two roots satisfy z^q=z+1, and their norms equal 1/N(s), as needed. When the trace is zero the roots are in F_q and cannot have that norm (the norm of such a root is z², so the equation would force z=0). Neither point in the resulting pair is a, since the other would then be x. Thus the number of triples of distinct circle points summing to x is one third the number of a with that trace test true.

For x≠0 write u=N(x). As a varies, x/a ranges over the norm-u coset. Its trace τ to F_q has multiplicity one at τ=0 and 2·Tr_Fq/F2(u/τ²) at τ≠0, by the same quadratic test. In the first test N(s)=1+u+τ. This gives a 32-term finite formula for each of the 30 norms u≠0,1. The respective counts of norm classes giving 4, 5, 6, 7 triples are **5, 10, 10, 5**. At x=0 there are 11 triples, the cosets on U of the order-three subgroup. The replay checks the trace calculation against every literal triple.

## Joint deletions and insertions

The triples for a fixed x are pairwise disjoint, since sharing a circle point would give two equal pair sums in the old Sidon set. Therefore at least four old sites must disappear for any insertion. More strongly, for each x enumerate every k-site deletion which hits all its triples: choose one member of each triple, then fill the remaining deletion slots, deduplicating. Multiplication by a circle point is an invertible F₂-linear map and acts transitively on U, so normalize any nonempty deletion to include 1. For each normalized deletion, the enumerated outside points are precisely those individually compatible with the surviving circle.

Then try to add k distinct outside points from its list. Maintain the exact set of used unordered-pair sums. Adding x requires that every new pair sum x+v with v a retained or previously added point be unused, and these new sums are distinct from one another. This proves the joint search exact, including collisions not visible in the individual triple menus. At k=6, 200,746 normalized deletions admit at least one outside point; 95,494 admit at least six individually. Nevertheless none gives six compatible insertions, after 1,504,040 attempted additions. The smaller k=4,5 cases also have no completion. This resolves the stated finite neighborhood only.

## Replay (Node.js)

The finite-field construction matches [Riemann's norm-circle convention](riemann_balanced_two_error_sibling_norm_circle_and_two_layers_20261212.md).

```js
function mod(a,b){while(a){const d=Math.clz32(b)-Math.clz32(a);if(d<0)break;a^=b<<d;}return a;}
function gf(m){
 let f;for(f=(1<<m)+1;f<1<<(m+1);f+=2){
  let ok=true;for(let d=1;2*d<=m&&ok;d++)for(let x=1<<d;x<1<<(d+1);x++)if(!mod(f,x)){ok=false;break;}
  if(ok)break;
 }
 const mul=(x,y)=>{let z=0;while(y){if(y&1)z^=x;y>>=1;x<<=1;if(x>>m)x^=f;}return z;};
 const pow=(x,n)=>{let y=1;while(n){if(n&1)y=mul(x,y);n>>=1;x=mul(x,x);}return y;};
 return {f,mul,pow};
}
const sum=A=>A.reduce((a,b)=>a^b,0);
function pairs(A){const p=new Set();for(let i=0;i<A.length;i++)for(let j=0;j<i;j++){
 const s=A[i]^A[j];if(!s||p.has(s))return null;p.add(s);
}return p;}
const q=32,F=gf(10),S=Array.from({length:q*q-1},(_,i)=>i+1).filter(x=>F.pow(x,q+1)===1);

const T=Array.from({length:1024},()=>[]);
for(let i=0;i<S.length;i++)for(let j=0;j<i;j++)for(let k=0;k<j;k++)T[S[i]^S[j]^S[k]].push([k,j,i]);
if(S[0]!==1)throw Error("reference mark");
for(let x=0;x<1024;x++)if(!S.includes(x)){
 const A=T[x].flat();if(A.length!==new Set(A).size)throw Error("triples not disjoint");
}

const K=Array.from({length:1024},(_,i)=>i).filter(x=>F.pow(x,32)===x);
function tr(x){let z=0;for(let i=0;i<5;i++){z^=x;x=F.mul(x,x);}if(z!==0&&z!==1)throw Error('trace');return z;}
function triples(u){
 let n=0;
 for(const t of K){
  const choices=t?2*tr(F.mul(u,F.pow(t,29))):1; // inverse squared: t^(-2) in F_32*
  const d=1^u^t;
  if(!d){if(choices)throw Error('impossible zero distance');continue;}
  n+=choices*tr(F.pow(d,30));
 }
 return n/3;
}
const H={};
for(const u of K)if(u!==0&&u!==1){const t=triples(u);H[t]=(H[t]||0)+1;}
for(let x=1;x<1024;x++)if(!S.includes(x)&&triples(F.pow(x,33))!==T[x].length)throw Error('triple formula');
console.log(H);
undefined
for(let k=4;k<=6;k++){
 const out=trade(S,T,k);
 if(out.solutions!==0)throw Error("trade");
 if(k===6&&(out.sets!==200746||out.near!==95494||out.pops!==1504040))throw Error("replay");
 console.log(out);
}

```
