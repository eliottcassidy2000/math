# Gap swaps that erase, and the exact primorial price of an alias register

The two [depth-45 witnesses differing at 210→214](https://github.com/eliottcassidy2000/each-problem/commit/5a347d7ff006984a76e4c61a98e922739da31a76) share their third cut. The exact local tests below apply to any nonnegative height tape, and a scalable family makes arbitrarily many arithmetic source bits disappear after just one cut. The [independent span-84 example](https://github.com/eliottcassidy2000/abstract-structures/commit/aaf4f74de657f5fca884ff9ca4bc26239c7a83b0) already gives two switches without the large-gap dilation used here.

## Which swaps disappear in one, two or three cuts?

Let x<y be adjacent heights and swap them. Write d=y−x and m=(x+y)/2. Work away from the boundary, with three unchanged sites on each side. The first row changes only at the two outer spokes; the center remains d.

- **One cut:** both immediate outside heights L,R must equal m.
- **At most two cuts:** for each side with next two heights L,A (nearest first), either L=m, or both |L−m|=d and |A−L|=d. For the second alternative the midpoint of |L−x| and |L−y| is max(d/2,|L−m|). A changed first-cut cell must have *both* its first-row neighbors equal to that midpoint; those neighbors are d and |A−L|.
- **At most three cuts:** write the local first row as (a,b,u,d,v,c,e) and after the swap as (a,b,U,d,V,c,e). Put A=|a−b|, F=|c−e|; put B=|b−u|, C=|u−d|, D=|v−d|, E=|v−c| and use primes for their switched versions. The two sides can be screened separately: on the left require |A−B|=|A−B′| and Ψ_(b,d)(u)=Ψ_(b,d)(U), and on the right require |E−F|=|E′−F| and Ψ_(d,c)(v)=Ψ_(d,c)(V), where Ψ_(i,j)(z)=min(|i−j|,|2z−i−j|). Then the only shared seam is |C−D|=|C′−D′|, equivalently C−C′=D−D′ or C+C′=D+D′. These are exactly the five affected output comparisons. independent local passes are not a substitute for the shared middle comparison.

Any opposite-parity swap leaves a nonzero parity difference at every finite depth on the full infinite tape: its polynomial is a shifted (1+X), which is not annihilated by a further power of (1+X) over F₂[X]. With height alphabet {0,1,2,3,4}, among the eight-site contexts with x<y, exactly 2,500 erase at cut one, 1,150 first at cut two, and 15,232 first at cut three. For the actual 210→214 switch the eight heights are (2,1,3,2,4,2,2,3), and the erase time is three.

## Exponentially many source aliases with one identical difference row

Take normalized gap modules (1,0,2,1) and (1,2,0,1), share each right endpoint with the next module's left endpoint, and concatenate m modules. The choice bit swaps 0,2 between two 1s, so every choice yields exactly the same first absolute-difference row and every later row. The raw label tuples have 3m+2 labels and span 12m+4. Their common offsets are 12j and 12j+4 for 0≤j≤m. For each 0≤j<m, one additionally chooses 12j+6 or 12j+10. These choices affect distinct positions. All labels are even, and the only residues present modulo 3 are 0,1.

Define D_m as the smallest positive integer dilation for which **every variant** is admissible, i.e. each variant misses some residue class at each prime. Then
```
D_m = product of the primes p with 5 ≤ p ≤ 6 floor(m/2)+1.
```
In fact the *union* of all the tuples after this same dilation is admissible. This does not concatenate to arbitrarily many aliases with a fixed raw gap cap: dilation grows the gaps.

**Proof.** For p>3 divide the undilated offsets by two, harmless mod p. The fixed addresses are now 6j and 6j+2, alternatives 6j+3 or 6j+5. For p=6k+1, m=2k can cover every residue with one variant: in the first k modules choose +3, in the last k choose +5. Grouping by 6j modulo p, the fixed sites supply offsets 0,1,2,5 and the chosen sites supply 3,4; the final residue 6k is fixed. For p=6k−1 use +5 first and +3 last: the fixed sites supply offsets 0,1,2,3 and the chosen sites supply 4,5, omitting only groups outside the residue range. Thus those primes must divide any admissible uniform dilation for m≥2k. If m≤2k−1, even the union misses residue 6k−2: it is 4 mod 6, which is not an available address, and adding either p exceeds the span in divided coordinates. Hence all other primes already miss a residue on the union. The conditions for 2 and 3 are automatic. Multiplication by a nonzero residue does not affect coverage, while multiplication by zero makes all sites identical. This proves both minimality and simultaneous admissibility.

More generally the minimum dilation for a register with fixed addresses and disjoint labeled binary slots can be found without comparing 2^m variants. For each prime p no greater than the number of addresses per tape, mark the residues the fixed addresses already cover. Join a remaining residue to each slot that can supply it. Some assignment covers everything exactly when a bipartite matching saturates those missing residues. Multiply the primes with a saturating matching. For this register the preceding construction beats the general algorithm by giving a closed answer.

## The lost bits are still visible to the source observer

Choose any prime q greater than the dilated span. In the forbidden starting residue set, the class −D_m(12j+6) is present exactly when the j-th module chose its +6 label. Checking those m named classes is both sufficient and necessary in the worst case for a binary-query observer to recover one of 2^m choices. A single full residue-set observation suffices, but no amount of later difference data distinguishes the choices. This is the nonlinear source analogue of keeping observation and arithmetic state separate in the [archived marked Rule 90 readout](https://github.com/eliottcassidy2000/math/blob/9af189bd82e336e2e5b780cffaea2d2fcdaaaa0e/research/ramanujan_rule90_state_recovery_two_cells_and_decimation_staircase_20261213.md).

Conditionally on Dickson's prime-tuples conjecture, each individual variant occurs as a consecutive-prime block arbitrarily far out. For each skipped position choose a distinct large prime exceeding the span and prescribe a starting class that makes just that position composite. On the resulting CRT progression the desired labels are still admissible: for primes dividing the progression modulus none of the desired positions was hit, and for other primes admissibility is unchanged. This uses a potentially different translation for each variant. It gives no unconditional consecutive-prime realization and no counterexample to Gilbreath.

## Replay

```js
const dif=a=>a.slice(1).map((x,i)=>Math.abs(x-a[i]));
const abs=Math.abs;
function two(a){
 const [A,L,x,y,R,B]=a,d=y-x,m=(x+y)/2;
 const side=(z,w)=>z===m||(abs(z-m)===d&&abs(w-z)===d);
 return side(L,A)&&side(R,B);
}
function test3(a){
 const [l0,l1,l2,x,y,r2,r1,r0]=a,d=y-x;
 const a0=abs(l0-l1), b=abs(l1-l2), c=abs(r2-r1), e=abs(r1-r0);
 const A=abs(a0-b), F=abs(c-e);
 const u=abs(l2-x),U=abs(l2-y),v=abs(r2-y),V=abs(r2-x);
 const B=abs(b-u),BP=abs(b-U),C=abs(d-u),CP=abs(d-U);
 const D=abs(d-v),DP=abs(d-V),E=abs(c-v),EP=abs(c-V);
 const psi=(l,r,z)=>Math.min(abs(l-r),abs(2*z-l-r));
 return abs(A-B)===abs(A-BP)&&psi(b,d,u)===psi(b,d,U)&&
 abs(C-D)===abs(CP-DP)&&psi(d,c,v)===psi(d,c,V)&&abs(E-F)===abs(EP-F);
}
function count(q){
 let hist=[0,0,0,0];const by={};
 for(let i=0;i<q**8;i++){
  let j=i,a=Array.from({length:8},()=>{let r=j%q;j=(j-r)/q;return r});
  const x=a[3],y=a[4];if(x>=y)continue;
  let u=a,v=a.slice();v[3]=y;v[4]=x;let k=0;
  while(k<3&&u.some((z,i)=>z!==v[i])){u=dif(u);v=dif(v);k++;}
  const got=u.every((z,i)=>z===v[i]);
  if(two(a.slice(1,7))!==(got&&k<=2)||test3(a)!==got)throw a;
  hist[got?k:0]++;
  if(got){const key=x+":" +y;by[key]??=[0,0,0];by[key][k-1]++;}
 }
 return [hist,by];
}
const H=count(5)[0];
if(H.join()!=="137368,2500,1150,15232")throw H;
function isPrime(n){if(n<2)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true;}
function model(m){
 const common=[0],slots=[];
 for(let j=0;j<m;j++){common.push(4+12*j,12+12*j);slots.push([6+12*j,10+12*j]);}
 common.push(4+12*m);return {common,slots};
}
function match(m,p){
 const {common,slots}=model(m);
 const F=new Set(common.map(x=>x%p));
 const missing=Array.from({length:p},(_,i)=>i).filter(x=>!F.has(x));
 const owner=Array(slots.length).fill(-1);
 function augment(x,U){
  for(let i=0;i<slots.length;i++)if(!U.has(i)&&slots[i].some(y=>y%p===x)){
   U.add(i);
   if(owner[i]<0||augment(owner[i],U)){owner[i]=x;return true;}
  }
  return false;
 }
 return missing.every(x=>augment(x,new Set));
}
function offsets(m,w){
 const {common,slots}=model(m);
 return common.concat(slots.map((p,j)=>p[(w>>j)&1])).sort((a,b)=>a-b);
}
function mandatory(m){
 return Array.from({length:3*m+3},(_,i)=>i).filter(isPrime).filter(p=>match(m,p));
}
let checks=0;
for(let m=1;m<=9;m++){
 const pList=Array.from({length:3*m+3},(_,i)=>i).filter(isPrime);
 const expected=mandatory(m), brute=new Set;
 const ref=dif(offsets(m,0).slice(1).map((x,i)=>(x-offsets(m,0)[i])/2-1)).join();
 for(let w=0;w<1<<m;w++){
  const a=offsets(m,w);
  const D=dif(a.slice(1).map((x,i)=>(x-a[i])/2-1));
  if(D.join()!==ref||a.length!==3*m+2)throw a;
  for(const p of pList)if(new Set(a.map(x=>x%p)).size===p)brute.add(p);
  checks++;
 }
 if([...brute].sort().join()!==expected.slice().sort().join())throw m;
}
console.log(checks);
for(let p=5;p<=500;p+=2)if(isPrime(p)){
 const k=Math.ceil((p-1)/6);
 if(!match(2*k,p)||match(2*k-1,p))throw p;
}
```

## Exact smallest residue clock, without a large prime

Let L=6 floor(m/2)+1. Every prime q≥5 with q≤L divides D_m and sees no choices; 2 and 3 also see none. For q≥5 above L, undo multiplication by 2D_m in the allowed-start residue set, so the raw address model is the divided one. The smallest prime that recovers all source switches is the first prime q≥5 above L, **skipping q=3m+2 when m is odd**.

To see this, write q=6k±1. Now the divided span 6m+2 is less than 2q. Distinct movable addresses have difference 0 or ±2 mod 6, so cannot coincide modulo q. A switch is invisible precisely when *both* its alternative addresses already occur among the common addresses. For q=6k+1, the +3 address collides with a common one exactly at j≥k, and the +5 address exactly at j≤m−k−1. These conditions are disjoint since q>L implies m<2k. For q=6k−1, the +5 address collides at j≥k−1 and the +3 address at j≤m−k. Since m≤2k−1, both collide only for m=2k−1, and then only at j=k−1. Hence all but that central switch are individually recoverable at q=3m+2, and every switch is recoverable at every other eligible q. For example, with three modules the admissibility scale is 35; mod 11 hides exactly the middle switch, whereas mod 13 recovers all three.

```js
for(let m=1;m<=30;m++)for(let p=5;p<=200;p++)if(isPrime(p)&&p>6*Math.floor(m/2)+1){
 const {common,slots}=model(m), fixed=new Set(common.map(x=>x%p));
 const all=slots.flat().map(x=>x%p);
 if(new Set(all).size!==all.length)throw [m,p,"movable collision"];
 const hide=slots.flatMap((v,i)=>v.every(x=>fixed.has(x%p))?[i]:[]);
 const want=m%2===1&&p===3*m+2?[(m-1)/2]:[];
 if(hide.join()!==want.join())throw [m,p,hide,want];
}
```
