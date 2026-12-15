# Two-defect zero moments in quadratic time in the short separation

The [two-parabola zero model](https://github.com/eliottcassidy2000/math/blob/5f289105eb5636d8b26a2118fd2da14855bf6086/research/gilbreath-two-defect-bucket-higher-moments-short-spacings.md) gives exact third and fourth factorial moments without needing the locations of long clean windows. All finite-prime corrections can be counted in O(ell² log q) modular operations for separation ell≤(q−1)/2, with neither a full field scan nor an ell³ forbidden-root check. This is especially useful for short spacings in large q. It does not recover an individual seed that stays empty across multiple blocks.

Let A be the left phases, j<ell, excluding e=ell/2 in F_q, and let F=A∪{e}. Thus the right ordinary phases are F_q minus F. Use chi for the quadratic character.

## Count forbidden incidences before counting roots

For a left phase a put G=4(ell−a), E=F minus {a}, and consider I(z)=a+G/(z−a). Its two-cycles in F_q minus {a} number (q−2−chi(G))/2. If f forbidden points in E are fixed and p internal two-cycles have both endpoints in E, the number of forbidden two-cycles is |E|−f−p. Compute f and p by applying I once per forbidden z and counting the paired endpoint only once. What survives gives all left-right-right triples.

For a left pair a,b the potential right phases solve z²−(a+b+4)z+ab+4ell=0. Its total number of distinct roots is 1+chi(Delta), with Delta=(a−b)²+8(a+b)+16−16ell. Rather than testing every forbidden z against every left pair, loop over (a,z) with z in F. If z=a then the equation has residual 4(ell−a)≠0. Otherwise there is only one possible partner:

    b = −[z²−(a+4)z+4ell]/(a−z).

If b is another left phase with b>a, add one to that pair's forbidden-root count. Subtract the count from 1+chi(Delta). Each remaining root contributes one left-left-right triple, and a pair retaining exactly two contributes one quadruple. Two parabolic branches rule out any other triples or quadruples. The previously known first and second moments then give the full ordinary bucket-size distribution by binomial inversion.

## New closed forms at two nearby spacings

At ell=4, for q≥23 let S=chi(−39)+chi(−15)+chi(−12). Then

    T3 = (3q−18−chi(3))/2 + S,     T4 = (3+S)/2.

The left phases are 0,1,3; their involutions lose 3,3,2 two-cycles. The three listed discriminants have no excluded roots in this prime range. At ell=5 and q≥53 let S sum chi over (−55,−44,−31,−16,−39,−28,−15,−23,−12,−7). Then

    T3 = (5q−38−chi(5)−chi(3)−chi(2))/2 + S,     T4 = (10+S)/2.

The left involution deletions are 5,5,5,5,3 and none of the ten pair polynomials has a forbidden root in that range. The exclusions can be checked over doubled integers Z=2z: compare (Z−2a)(W−2a) to 16(ell−a), and check Z²−2(a+b+4)Z+4ab+16ell. At ell=4 all nonzero collision numerators and discriminants have prime factors at most 19; at ell=5 they have prime factors at most 47.

Direct census agreed on all 566 prime/separation cases through q=101. At q=101 the new (T3,T4) values are (140,0) and (230,3). This exact short-spacing algorithm complements the [block-by-block conic bound](https://github.com/eliottcassidy2000/math/blob/6e35d4cefbb6072dfb6815e5914035b5c8bb9d87/research/gilbreath_two_defect_local_occupancy_law_and_pair_sum_geometry_20261215.md) and the [phase automaton](https://github.com/eliottcassidy2000/math/blob/8ff12b0277b70ef6aa012bfc2fbd58ebdb704a09/research/gilbreath-periodic-residue-ceilings-polynomial-phase-automaton.md). Finding a forbidden partner at most once is analogous to the [marked secant comparison](https://github.com/eliottcassidy2000/absolute-shtuka/blob/31b171c75ff183bf5470d4923ef3c262d39bebcd/notes/project04-named-newton-cheap-columns-and-extra-names.md), but does not replace its marked coordinate with the total count.

```js
function moments(q,l){
const mod=x=>(x%q+q)%q;
function pow(x,j){let u=1;for(x=mod(x);j;j=Math.floor(j/2)){if(j%2)u=u*x%q;x=x*x%q;}return u;}
const inv=x=>pow(x,q-2), chi=x=>{const a=pow(x,(q-1)/2);return a===q-1?-1:a;};
const e=mod(l*inv(2)),A=Array.from({length:l},(_,i)=>i).filter(i=>i!==e),F=new Set([...A,e]);
const pos=new Map(A.map((x,i)=>[x,i])),bad=new Uint8Array(A.length**2);
let T3=0,T4=0;
for(let i=0;i<A.length;i++){
 const a=A[i],g=4*(l-a),E=[...F].filter(z=>z!==a);let fixed=0,inside=0;
 for(const z of E){const zi=inv(z-a),w=mod(a+g*zi);
  if(w===z)fixed++;else if(w>z&&F.has(w))inside++;
  const b=mod(-(z*z-(a+4)*z+4*l)*inv(a-z)),j=pos.get(b);
  if(j!==undefined&&j>i)bad[i*A.length+j]++;
 }
 T3+=(q-2-chi(g))/2-E.length+fixed+inside;
}
for(let i=0;i<A.length;i++)for(let j=i+1;j<A.length;j++){
 const a=A[i],b=A[j],D=(a-b)**2+8*(a+b)+16-16*l,
   k=1+chi(D)-bad[i*A.length+j];
 T3+=k;T4+=+(k===2);
}
return [T3,T4];
}
function direct(q,l){
 const e=(l*(q+1)/2)%q;let t=0,u=0;const count=new Uint8Array(q);
 for(let k=0;k<q;k++){count.fill(0);
  for(let j=0;j<q;j++)if(j!==e){
   const v=-(j*(j-1)/2-2*Math.max(j-l,0)+(2*l-4*j)*k);
   count[(v%q+q)%q]++;
  }
  for(const z of count){t+=z===3?1:z===4?4:0;u+=+(z===4);}
 }
 return [t,u];
}
let tested=0;
for(let q=5;q<=101;q+=2){
 if(Array.from({length:Math.floor(Math.sqrt(q))-1},(_,i)=>i+2).some(d=>q%d===0))continue;
 for(let l=1;l<=(q-1)/2;l++){
  if(moments(q,l).join()!==direct(q,l).join())throw Error([q,l]);
  tested++;
 }
}
if(tested!==566)throw Error(tested);
```
