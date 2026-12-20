# Three traversals at fixed cap: a cubic residue join

The [fixed-cap doubled ramp](https://github.com/eliottcassidy2000/math/blob/1978406a8cccfc3ab6f0432ffe61d23859e1c90e/research/littlewood-gilbreath-fixed-cap-doubled-triangular-ramp.md) leaves one shortfall: a third traversal drifts by J²-1 in the prime offsets. Keeping that shift explicitly gives **all-prime-admissible templates of depth at least 3H-7628 at every H>=2544 with H not 1 mod 3**, still with attained cap H and apex H-2. The constant is an explicit upper bound on retreat for a sufficient residue bank, not claimed sharp. This constructs admissible templates, not actual consecutive primes.

Use the half-gap word
```
H, 1,2,...,J, J-1,...,2,1, 2,...,J .
```
Only its first difference at depth one is large; all the other differences in that row are 1. The next row is H-2 followed by zeros, so each prefix from depth two through 3J-2 works as an integer cone. If T denotes the triangular residue image, all nonzero-index offsets in half-gap units are in the three sets
```
H+T,  H+J²-T,  H+J²-1+T .
```
There is also the initial zero.

## Large primes: a cubic square-class test

For a potential miss H+t, the three required nonsquares are given by affine forms of t; using z=8t+1 the forms are z, C-z, z-E, where C=8J²+2 and E=8(J²-1). Their roots are 0,C,E. C-E=10, so for q>=37 the second and third roots cannot collide. If E=0 the first and third forms coincide. If C=0 then (2J)²=-1 and the first and second have identical square classes. In either collision case the remaining two-form problem has at least two misses by the [two-form count](https://github.com/eliottcassidy2000/math/blob/1978406a8cccfc3ab6f0432ffe61d23859e1c90e/research/littlewood-gilbreath-fixed-cap-doubled-triangular-ramp.md).

When the roots are distinct, expand product(1-chi(form))/8 over the field. The linear sums vanish, the three quadratic sums are bounded in absolute value by 1, and the cubic sum is at most 2 sqrt(q) in magnitude by the Hasse–Weil bound applied to the smooth cubic curve y²=z(C-z)(z-E) ([Weil's finite-field paper](https://math.ucr.edu/~res/math205B-2021/app2number-theory/weil-conjectures1949.pdf)). Removing the three roots costs at most 3/2. Thus at least (q-15-2 sqrt(q))/8 points make all three forms nonsquares. This bound exceeds 1 at q=37 and increases, leaving at least two choices of t. The initial zero can fill at most one.

## Small-prime schedule

For q=3 require J nonzero and H not 1 mod 3. Take J=±1 mod 5. At 7 take J=±1 unless H=3 mod 7, when take J=±3. Direct checks on the three triangular images give at least one miss other than the initial zero for these choices. For the small primes q=11,13,17,19,23, keep the J classes with at least two misses before allowing for zero:
```
11: 1,5,6,10
13: 1,4,5,8,9,12
17: 0,1,2,5,12,15,16
19: 1,3,4,6,7,8,9,10,11,12,13,15,16,18
23: all except 6,17
```
At 29 and 31 all J residues already have at least two misses. The two CRT schedules (for the two choices at 7) each have 395,136 residues in period 111,546,435; their exact largest cyclic gaps are 2543 and 2400. Thus a suitable J lies in [H-2542,H] in either case. In particular J>=2 for the stated H. This leaves depth 3J-2>=3H-7628.

```js
const mod=(x,q)=>(x%q+q)%q;
function misses(q,J){
  const T=new Set(Array.from({length:q},(_,i)=>i*(i+1)/2%q));
  return Array.from({length:q},(_,t)=>t).filter(t=>
    !T.has(t)&&!T.has(mod(J*J-t,q))&&!T.has(mod(t-J*J+1,q)));
}
const bank=[];
for(const q of [3,5,7]){
  for(let h=0;h<q;h++){
    if(q===3&&h===1)continue;
    const S=q===3?[1,2]:q===5?[1,4]:h===3?[3,4]:[1,6];
    for(const j of S)if(!misses(q,j).some(t=>mod(h+t,q)))throw Error([q,h,j]);
  }
}
for(const q of [11,13,17,19,23,29,31]){
  const S=Array.from({length:q},(_,j)=>j).filter(j=>misses(q,j).length>=2);
  if(S.length<q)bank.push([q,S]);
}
for(const [r,expected] of [[[1,6],2543],[[3,4],2400]]){
  let a=[0],M=1;
  for(const [q,S] of [[3,[1,2]],[5,[1,4]],[7,r],...bank]){
    let t=1;while((M*t)%q!==1)t++;
    const next=[];
    for(const x of a)for(const s of S)next.push(x+M*mod((s-x)*t,q));
    a=next;M*=q;
  }
  a.sort((x,y)=>x-y);
  let g=a[0]+M-a.at(-1);
  for(let i=1;i<a.length;i++)g=Math.max(g,a[i]-a[i-1]);
  if(a.length!==395136||M!==111546435||g!==expected)throw Error([a.length,M,g]);
}
```

A fourth traversal would create another form; unlike this three-form chart, opposite-sign collisions need a fresh check. The proof gives no indefinite fixed-cap trajectory and no conclusion about the wall beginning at prime 2.
