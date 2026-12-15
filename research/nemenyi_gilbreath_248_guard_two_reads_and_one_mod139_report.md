# Two modular reads, or one wider read, decide the full projected guard

The [six-deficit projection](https://github.com/eliottcassidy2000/math/blob/1873f69c5caa051e655df9441b4889a87593c428/research/gilbreath_mod6_guard_combined_coverage_crt_frontier.md) uses (a,b,c,d,e,z) at (+16,+17,+40,+41,+42,+98) with lengths (2,2,7,6,7,2). Its exact existential failure predicate is z=1 or a=b=1 or (c≥5,d=5,e=6). Deciding it certifies precisely the 876 universally safe tuples; it is not a claim about every nuisance choice on rejected tuples.

- **Two reads:** a+b+3z mod 6 and H=c+2d+2e mod 29. The first must be 0 or 1, and the second must not be 27 or 28. The second modulus **29** is minimal when the first read is held fixed, even if choosing the second linear form adaptively.
- **One read:** 83(a+b)+27z+H mod **139**. Accept residues 0…26 or 83…109. Modulus 139 is minimal in this one-read scheme with the inner score H fixed. It is not asserted minimal over every choice of inner coefficients.

These are positive weighted interval reads by taking all nuisance weights multiples of the relevant modulus and centering known terms. The [three-read bank ending in modulus 19](https://github.com/eliottcassidy2000/math/blob/927fd36a7e6ebcd78bf98f2213a897e0b1abcc47/research/gilbreath_248_guard_three_stage_full_coverage_mod19.md) reads d separately instead of packing it into the larger alphabet.

## Two reads: the exact residual test

Fix an acceptable outer assignment. Complement the deep coordinates to x=6−c, y=5−d, w=6−e. The two bad corners are now (0,0,0) and (1,0,0). A linear read Ax+By+Cw mod q can separate them from all good points only if A has order at least seven. Otherwise a point with 2≤x≤6 and y=w=0 aliases one of the bad corners. For every (y,w)≠(0,0), the residue By+Cw must avoid all eight values jA for −6≤j≤1. B and C cannot be zero. These conditions are also sufficient. The exhaustive check below tries every coefficient triple for q≤29 and first finds (1,2,2) at 29. The accepted first answer leaves the full deep box on every good outer assignment, so adaptively picking a different second form cannot help.

## One H-based read: an exact packing bound

Good deep scores fill [0,26]; the only bad deep scores are 27 and 28. With a general read H+Aa+Bb+Zz mod q, the good outer assignments start their score intervals at 0,A,B. They must use shifts A,B both nonzero, otherwise the bad assignment a=b=1 aliases a good assignment. Distinct good starts must have circular distance at least 29: a shorter shift aliases a bad tail of one interval with the other's safe part.

If A≠B, all three safe intervals are disjoint, and the three bad intervals starting at Z,Z+A,Z+B are disjoint, requiring at least 3·27+3·29 residues. If A=B, the two safe intervals occupy 54 residues. The three bad intervals starting at Z,Z+A,Z+2A have disjoint consecutive pairs. The only possible overlap is first versus third, and it is at most two: 2A is itself a bad outer start and its interval must avoid [0,26], forcing the circular distance from 2A to 0 to be at least 27. The bad intervals therefore occupy at least 85 residues. They cannot overlap the 54 safe ones, proving q≥139. At q=139 choose A=B=83,Z=27: the bad starts are 27,54,110 (with 27 repeated), covering the complement of the two safe intervals.

This does not infer the supplied envelope or a distribution on actual primes. The replay checks the exact modular bounds in these two architectures and tests every projected tuple against both attaining decoders.

```js
function find(){
for(let q=2;q<=29;q++)for(let a=1;a<q;a++){
 let V=new Set(Array.from({length:7},(_,x)=>a*x%q));
 if(V.size!==7)continue;
 let J=new Set(Array.from({length:8},(_,x)=>((1-x)*a%q+q)%q));
 for(let b=1;b<q;b++)for(let c=1;c<q;c++){
 let ok=true;for(let y=0;y<6&&ok;y++)for(let z=0;z<7;z++)if(y+z&&J.has((b*y+c*z)%q)){ok=false;break;}
 if(ok)return {q,a,b,c};
 }
}}
function search(){
for(let q=29;q<=145;q++){
 const pos=(x)=>(x%q+q)%q,gg=Array(q).fill(true),gb=Array(q).fill(true);
 for(let d=0;d<q;d++)for(let i=0;i<27;i++){
  if(pos(i-d)<29)gb[d]=false;
  if(pos(i-d)>=27&&pos(i-d)<=28||pos(i+d)>=27&&pos(i+d)<=28)gg[d]=false;
 }
 for(let a=1;a<q;a++)if(gg[a])for(let b=a;b<q;b++)if(gg[b]&&gg[pos(b-a)]){
  const good=[0,a,b],p=pos(a+b),isBad=t=>good.every(x=>gb[pos(t-x)]);
  if(!isBad(p))continue;
  for(let z=0;z<q;z++)if([z,pos(z+a),pos(z+b),pos(z+p)].every(isBad))return {q,a,b,z};
 }
}}
const U=find(),V=search();
let safe=0;
for(let a=0;a<2;a++)for(let b=0;b<2;b++)for(let c=0;c<7;c++)for(let d=0;d<6;d++)for(let e=0;e<7;e++)for(let z=0;z<2;z++){
 const h=c+2*d+2*e,expected=!z&&a+b<2&&(c<5||d<5||e<6),t=(83*(a+b)+27*z+h)%139;
 if(expected!==((a+b+3*z)%6<2&&h%29<27)||expected!==(t<27||t>=83&&t<110))throw Error("decoder");
 safe+=expected;
}
if(U.q!==29||V.q!==139||safe!==876)throw Error("frontier");
console.log({twoReadDeepModulus:U,oneReadPackedModulus:V,safe});

```
