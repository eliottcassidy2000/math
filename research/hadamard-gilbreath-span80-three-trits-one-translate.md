# A single interval hosting the three fixed span-80 shapes needs diameter at least 3860

The [nine verified windows](https://github.com/eliottcassidy2000/math/blob/2ffae080b28e210c73176c9a7ef3a48c9acfec03/research/heraclitus-gilbreath-ternary-full-isolated-trit-global-span80.md#all-three-possible-mod-9-phases-now-attained) realize the full trit at every allowable phase, but use different starts. Require instead the **three specific, oriented** span-80 shapes there, in any order, with all starts congruent modulo 9 and occurring as translates of one fixed block. The minimum admissible diameter is **3860**. At that diameter there is exactly one ordered placement:

    trit 0 starts at offset 0;
    trit 1 starts at offset 3150;
    trit 2 starts at offset 3780.

No actual simultaneous prime realization is claimed. The diameter is an unconditional lower bound for such a cluster starting above 29, and conditionally sharp for actual consecutive-prime windows under Dickson. It is not a classification of other isolated trit fibers, or of independently reflected shapes.

## Exact finite reduction

Each of the three shapes individually forces the same start residues modulo 3,5,7, namely 2,3,5. Their starts are odd and congruent mod 9, so their differences are multiples of lcm(2,9,5,7)=630. Their windows are therefore disjoint. Given diameter at most 3860, test all choices 1≤a<b≤6 in units of 630, and all six orders. This is 90 marked placements. Test the union of selected offsets for saturation at primes 3 through 29. The result is unique, and no higher prime can be saturated since the union has just 30 sites. For the survivor the allowed starting phases at 11 and 13 are uniquely 6 and 6; phases modulo 9 can independently be 2,5,8. The prime-2 test just requires an odd start.

A selected-site certificate also gives a consecutive-window construction conditionally: for every hole inside any of the three 80-spans, impose a separate prime divisor larger than 3860. These divisors clear the skipped sites without also hitting a selected site. CRT combines them with any chosen allowable small-prime phases. The remaining 30 forms on that progression are jointly admissible, so Dickson gives infinitely many clusters. This construction does not impose conditions on primes between the three windows.

```js
const S=[[0,6,8,14,18,24,26,36,56,80],
         [0,6,8,14,18,24,26,54,74,80],
         [0,6,8,14,18,24,26,54,56,80]];
const P=[3,5,7,11,13,17,19,23,29];
const A=(V,p)=>Array.from({length:p},(_,i)=>i).filter(i=>V.every(x=>(i+x)%p));
for(const p of [3,5,7])if(S.map(V=>A(V,p).join()).some((x,i,V)=>x!==V[0]||x.length!==1))throw Error('phase');
const out=[];
for(let b=2;b<=6;b++)for(let a=1;a<b;a++)for(let i=0;i<3;i++)for(let j=0;j<3;j++)if(i!==j){
 const k=3-i-j;
 const V=[...S[i],...S[j].map(x=>x+630*a),...S[k].map(x=>x+630*b)];
 if(P.every(p=>A(V,p).length))out.push([630*a,630*b,i,j,k]);
}
if(JSON.stringify(out)!=='[[3150,3780,0,1,2]]')throw Error('catalog');
```
