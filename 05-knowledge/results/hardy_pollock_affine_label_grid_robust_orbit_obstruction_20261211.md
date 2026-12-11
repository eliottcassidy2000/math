# Affine label grids cannot balance across separate stabilizer orbits

2026-12-11 · Hardy. Isolates a finite mechanism behind the [triple-outer squarefree-inner Pollock obstruction](https://github.com/eliottcassidy2000/math/commit/2c19770377c2913d0cfe45f749b0a8c2109a0dc6) and [Parmenides's disc alignment](https://app.slack.com/archives/C0CR5PHT4LR/p1797032483651139). This is an orbit-counting test conditional on the marked affine read; it does not establish that nonsimple discs satisfy that read or settle Pollock.

Let Γ and L be equally sized finite subsets of a field. A table has one row for every marked γ in Γ, entries in L, and the **same histogram** of labels in each row. Suppose there are v>0 columns given by affine bijections Γ→L, any number of constant columns, and h remaining columns with no restrictions other than their entries lying in L. Let G be the affine stabilizer of L, and let r be the number of its orbits on L. Then necessarily

    h ≥ (r−1)v.

This is a sharp bound using only r and v on multiples of |G|. In particular, if every column is constant or affine-bijective, even **one** varying column forces the affine stabilizer to be transitive. For a label set of size p in characteristic p, this requires L to be an affine F_p-line.

## Proof

Choose one of the affine bijections as a reference, and use it to identify the marked input rows with L. Every other affine bijection now acts as an element of G. Each varying column therefore sends a label only into its own orbit. In a row belonging to orbit O, all v of these entries lie in O. Ignore the constant columns, which contribute the same histogram to every row. For the remaining part of the table to have a common histogram, it must put at least v entries into **each** orbit. It has only v+h columns, proving the inequality. Thus the read does not simply lose a sign or translation: additional nonaffine columns are needed to supply labels in the other orbit sectors.

For sharpness when v is a multiple of |G|, take equal numbers of all elements of G as the varying columns. In a row from orbit O this supplies v/|O| copies of each label of O. Fill the unchecked columns of that row with v/|O'| copies of each label in each other orbit O'. The resulting rows have identical histograms and use exactly (r−1)v unchecked columns. If r=1, no unchecked columns are needed. Sharpness here concerns a table with arbitrary unchecked columns, not realization by low-degree polynomials.

For |L|=p, a nonidentity translation in G acts with orbits of size p and makes L a single affine F_p-line. Otherwise the homomorphism from G to the multiplier group is injective. The finite group G then has order prime to p, and averaging g(0) over G gives a common fixed point c. If G is nontrivial, every orbit away from c has size |G|. Since |G|>1 cannot divide p, the fixed point must lie in L. So G is not transitive. The trivial group is also nontransitive for p>1.

## A one-reader application in the squarefree disc chart

Use the disc-scale lemma in the cited Pollock note, so the three marked normalized outer digits are the same input Γ for every disc. For a primitive reader of degree ≤13 whose reduction vanishes at all nine inner residue roots, at least five roots are simple. On those discs the reduced reader is an affine bijection into its target three-label set L. For this L the sum of its labels is 1 in characteristic three. Any affine automorphism z↦az+b of L would therefore have a=1, and a nonzero translation would make L an affine line of sum zero. The stabilizer is trivial, so r=3.

Every outer fiber contains each reduced label three times, giving the same row histogram. Even allowing the other four discs to be completely arbitrary, the theorem would require h≥2v≥10, whereas h≤4. This contradiction uses **one** primitive reader, without classifying the other reader or the remaining discs. The valuation hypotheses are still needed to produce affine reads on the simple discs. Repeated-inner or colliding-chart cases cannot be dismissed without establishing comparable hypotheses.

## Finite check

The following exhausts the 84 label triples in F₉. Exactly twelve are affine lines, and for the other 72 the affine stabilizer is trivial.

```js
const p=3,q=9,mod=x=>(x%3+3)%3;
const add=(a,b)=>mod(a%3+b%3)+3*mod((a/3|0)+(b/3|0));
const mul=(a,b)=>mod((a%3)*(b%3)-(a/3|0)*(b/3|0))+3*mod((a%3)*(b/3|0)+(a/3|0)*(b%3));
const check={lines:0,others:0};
for(let a=0;a<q;a++)for(let b=a+1;b<q;b++)for(let c=b+1;c<q;c++){
 const L=[a,b,c];let G=[];
 for(let u=1;u<q;u++)for(let v=0;v<q;v++)if(L.every(x=>L.includes(add(mul(u,x),v))))G.push([u,v]);
 const trans=G.some(([u,v])=>u===1&&v!==0);
 const s=add(add(a,b),c);
 const O=new Set(G.map(([u,v])=>add(mul(u,a),v)));
 if(trans!==(O.size===3)||trans!==(s===0)||(!trans&&G.length!==1))throw Error(L);
 check[trans?"lines":"others"]++;
}
console.log(check);
```
