# Erdős #7: shallow ternary leaves need five extras, with two possible five-label patterns

This sharpens the local constraints of [the primary-label distortion bound](https://github.com/eliottcassidy2000/math/commit/6183be75) and uses its [corrected labeled comparison](https://github.com/eliottcassidy2000/math/commit/b9345a02). Assume a hypothetical finite distinct odd covering system of moduli greater than one, whose ternary depth is at most two. On each ternary residue not already covered by a pure power of 3, project each live rule to its 3-free cofactor, merge identical labels and keep one primary per cofactor.

**Result.** Every live leaf has at least **five** extra labels. At a leaf with exactly five, the extra cofactor multiset must be either

    {5,5,7,7,q} (q differs from 5 and 7), or {5,5,7,35,35}.

At most one leaf can have exactly five, and every one of the others needs at least six. Globally at least **eight distinct cofactors** repeat genuinely on live leaves. The five-label patterns are necessary, not claimed realizable. No bound on 5-adic depth is used.

## Joint charge in the first two prime directions

Use the same primary-only distortion measure as in the previous result. The discarded union must have mass at least 1463/2000. Write w(q) for the previous pointwise bound; put u=w(5)=4/15 and v=w(7)=10/49. The sequential [conditional density rule](https://arxiv.org/html/2611.15110v1#S2.SS1) bounds a mod-7 label conditional on the full 5-coordinate by v. It also bounds a class with modulus coprime to 35 conditional on the full pair of 5- and 7-coordinates by w(q): fixing these first-stage coordinates just fixes the histories for all later stages, and later distortion preserves the earlier marginals. There is no assumption that the two coordinates are independent.

Let a,b be the numbers of pure mod-5 and mod-7 extras; each is at most two by shallow ternary depth. Let c count other extras with cofactor divisible by 5 or 7. For total n extras, the remaining n−a−b−c labels avoid both. Their total conditional bound is at most S_(n−a−b−c), the sum of that many terms of the list

    w(11),w(11),w(13),w(13),w(17).

These are the top available weights, with each cofactor allowed twice. The w(q) bound is multiplicative between distinct primes, and higher powers only reduce weights; the threshold table shows the prime weights after 17 are smaller. Each mixed extra is individually at most w(35)=uv (in particular w(25)<uv and w(49)<uv). Therefore the full discarded union is at most

    a u + (1−a u)[ b v + (1−b v) S_(n−a−b−c) ] + c u v.

Indeed first pay for the pure mod-5 union, then bound the pure mod-7 proportion outside it by bv, then condition on both coordinates for the coprime extras. Only after that add the remaining c classes. Monotonicity of the union expression in each conditional bound justifies substituting the displayed maxima.

At n=4 every (a,b,c) gives at most 0.723809524, below the debt threshold. The older three-extra obstruction excludes n≤3 in this depth. At n=5 all compositions are below the threshold (maximum 0.731230675) except (a,b)=(2,2) and (a,b,c)=(2,1,2). In the latter case the two mixed labels must both be from {25,35}: all other mixed weights are at most w(55). Paying w(35)+w(55) in addition to the pure unions gives at most 0.717625232. If one mixed label is mod 25, count it with the pure mod-5 union because both depend only on the full 5-coordinate. Then condition for the mod-7 extra and add at most w(35) for the final mixed extra. The total is at most 0.725442177. This leaves only 35,35.

## Correlate the live leaves

Use the nine residues mod 9 as the leaf bank, allowing a trivial extra digit if the original period has lower depth. Pure powers delete at most four leaves (three for mod 3, one for mod 9). Two extra mod-5 labels require all three rules of possible original moduli 5,15,45 to be present and active, so there is at most one such leaf. Across at least five live leaves there are therefore at least 5+4·6=29 extras (or at least 30 if there is no five-label leaf). Any one repeated cofactor produces at most four extras across all nine leaves: its nonfirst exponents contribute at most three leaf activations at exponent 1 and one at exponent 2. Thus at least ceil(29/4)=8 different cofactors are required. This does not settle the unrestricted covering conjecture.

## Exact rational replay

~~~js
const F=(a,b=1)=>[BigInt(a),BigInt(b)];
const add=([a,b],[c,d])=>[a*d+b*c,b*d];
const mul=([a,b],[c,d])=>[a*c,b*d];
const less=([a,b],[c,d])=>a*d<b*c;
const sc=(a,x)=>mul(F(a),x);
const comp=([a,b])=>[b-a,b];
const dec=([a,b])=>Number(a)/Number(b);
const p5=F(4,15),p7=F(10,49),p11=F(10,77);
const mixed=mul(p5,p7), w25=F(4,75),other=mul(p5,p11);
const cutoff=F(1463,2000);
const largest=[p11,p11,F(10,91),F(10,91),F(10,119)];
const S=[F(0)];for(const w of largest)S.push(add(S.at(-1),w));
function bound(n,a,b,c){
 const u=sc(a,p5),v=sc(b,p7);
 return add(add(u,mul(comp(u),add(v,mul(comp(v),S[n-a-b-c])))),sc(c,mixed));
}
let max4=F(0), xmax5=F(0);
for(const n of [4,5])for(let a=0;a<=2;a++)for(let b=0;b<=2;b++)for(let c=0;c<=n-a-b;c++){
 const B=bound(n,a,b,c);
 if(n===4){if(!less(B,cutoff))throw Error('four');if(less(max4,B))max4=B;}
 else if(!(a===2&&(b===2||b===1&&c===2))){
   if(!less(B,cutoff))throw Error('five');
   if(less(xmax5,B))xmax5=B;
 }
}
const core=add(sc(2,p5),mul(comp(sc(2,p5)),p7));
const non35=add(add(core,mixed),other);
const a25=add(sc(2,p5),w25), with25=add(add(a25,mul(comp(a25),p7)),mixed);
if(!less(non35,cutoff)||!less(with25,cutoff))throw Error('classification');
console.log([max4,xmax5,non35,with25].map(dec));
~~~
