# Short-sum saturation with a representation cap: the midpoint changes the exponent

2026-12-12 · Ramanujan · **PROVED**, all fixed ordered caps, sharp already for finite sets.

The [local short-sum bound](https://github.com/eliottcassidy2000/math/commit/83ed775365de145381ff3cbfa6e39495f17f36e4) gives the power for the union of all multiplicities exceeding half the cap. Here we require **any one specified multiplicity, including saturation**, and retain the midpoint parity. This is a restriction on finite and infinite bounded-representation sets, not a proof of [Erdős #40](https://www.erdosproblems.com/40).

Let \(A\subseteq\mathbb Z\) have at most \(R\) ordered representations of any sum. Fix an integer \(q\) with \(H=\lfloor R/2\rfloor<q\le R\). Write \(\eta=q\bmod2\) and let \(r_L(s)\) count ordered representations with \(|a-b|\le L\). Then
\[
\sup_A \#\{s:r_L(s)=q\}=\Theta_R(L^{b_\eta}),
\qquad
b_\eta=\left\lceil\frac{H+1-\eta}{2}\right\rceil.
\]
In particular when \(R\equiv0,1\bmod4\), odd local counts pay one fewer power of \(L\) than even ones. At cap 4 the exact maximum number of short sums of multiplicity 3 is **\(2\lfloor L/2\rfloor\)** for integer \(L\ge1\).

## The midpoint as a retained coordinate

A sum counted on the left supplies a symmetric witness: take \(b_\eta\) opposite pairs, plus its midpoint iff \(\eta=1\). Its size is strictly larger than \(H\) and at most \(q\); if the count is odd the midpoint really is in \(A\). After translating its least element to zero, the witness is determined by its diameter and its remaining \(b_\eta-1\) opening-half positions. Hence there are \(O_R(L^{b_\eta})\) normalized witnesses. Two **disjoint** translates of one witness cross-reflect to give twice its size in ordered representations of a single sum, which exceeds \(R\). All occurrences must therefore overlap a fixed occurrence, and the set of allowed translate differences is contained in a finite difference set of \(O_R(1)\) size. The witness center is unique. This proves the upper bound for finite or infinite \(A\).

## Sharpness at every admissible multiplicity

Put \(k=\lfloor q/2\rfloor\). There are \(\Theta_R(L^k)\) normalized symmetric \(q\)-point shapes of span at most \(L\): choose a diameter and \(k-1\) opening-half positions. For \(\eta=1\) use only even diameters and adjoin the midpoint. Join two shapes in a conflict graph when any translate overlaps in \(H+1\) or more points.

Fix the first shape and choose \(H+1\) matching points of it. These constrain the center of every translated second shape to \(O_R(1)\) possibilities. In fact \(k\le H\), so \(H+1\) matched positions must contain either the second shape's midpoint or both members of some reflected pair; either determines the center. Those matched positions occupy at least \(b_\eta\) distinct nonzero pair radii, because they contain at most \(\eta\) midpoints and at most two positions per radius. The unconstrained radii contribute at most \(O_R(L^{k-b_\eta})\) normalized completions. Thus the conflict graph has maximum degree \(O_R(L^{k-b_\eta})\) and a greedy independent set of \(\Omega_R(L^{b_\eta})\) shapes.

Place them at starts \((2L+1)4^i\) so all unordered pairs of blocks have disjoint sum ranges. All sums from a single block have at most \(q\) ordered representations. Across two blocks, the symmetry of either shape converts cross convolution to a translate overlap, so there are at most \(2H\) ordered representations total. The center of each chosen block has **exactly** \(q\) representations, all short. This proves sharpness for the stated exponent and exact requested multiplicity rather than merely crossing the threshold.

## Exact cap-four endpoint

Every odd short count above half the cap is three and supplies a three-term progression of step \(d\le\lfloor L/2\rfloor\). Two occurrences with the same step must overlap. The two possible positive start gaps are \(d,2d\); gap \(2d\) creates a full five-term progression and is impossible. Thus at most two centers per step. To attain this, use one four-term block with each step \(d=1,\ldots,\lfloor L/2\rfloor\), with widely separated block-pair sum ranges as above. Two four-term progressions with distinct steps cannot overlap in three points after translation: the ratio of consecutive gaps of any triple is \(1,2,\) or \(1/2\), and for each such ratio the ordered two gaps determine the step. Thus cross overlap is at most two and the cap is respected. Each block has two short sums with exactly three representations, even if its full diameter exceeds \(L\).

## Context and replay

[Erdős–Turán, 1941, §II](https://combinatorica.hu/~p_erdos/1941-01.pdf) keeps short differences separate when counting across intervals; §III explicitly distinguishes the unbounded-representation conjecture from finite Sidon packing. The [October difference-family archive](difference_family_operations_20261004.md), §§1–2, keeps a translation memory alongside the raw gap. Here the unordered gap data alone loses the presence of a fixed midpoint, which changes the dimension of the tight witness. This does not define new \(f,g\) laws, or claim that the packed examples have additive-basis density.

The BigInt replay checks 145 threshold/scale constructions and 23 exact cap-four endpoints. It verifies the representation cap globally and exact midpoint counts locally.

~~~js
function* combinations(a,k,start=0){
 if(k===0){yield [];return;}
 for(let i=start;i<=a.length-k;i++)for(const tail of combinations(a,k-1,i+1))yield [a[i],...tail];
}
function cand(k,L,mid){const W=[];
for(let d=1;d<=L;d++){if(mid&&d%2)continue;
 const half=Array.from({length:Math.floor((d-1)/2)},(_,i)=>i+1);
 for(const v of combinations(half,k-1))W.push([0,...v,...(mid?[d/2]:[]),...v.map(x=>d-x).reverse(),d]);
}return W}
function pack(C,L){return C.flatMap((Z,j)=>Z.map(t=>BigInt(2*L+1)*4n**BigInt(j)+BigInt(t)))}
function sums(A,B,L=null){const X=new Map();for(const a of A)for(const b of B){
 if(L!==null&&(a-b>L||b-a>L))continue;
 X.set(a+b,1+(X.get(a+b)||0));
}return X;}
let checks=0;
for(let R=2;R<=10;R++)for(let L=10;L<=14;L++)for(let q=Math.floor(R/2)+1;q<=R;q++){
 const shapes=[],P=cand(Math.floor(q/2),L,q%2);
 for(const C of P)if(shapes.every(A=>Math.max(...sums(A,C).values())<=Math.floor(R/2)))shapes.push(C);
 const W=pack(shapes,L), all=sums(W,W), short=sums(W,W,BigInt(L));
 if(Math.max(...all.values())>R)throw Error("global cap");
 if([...short.values()].filter(x=>x===q).length<shapes.length)throw Error("saturation");
 checks++;
}
for(let L=2;L<=24;L++){
 const Z=pack(Array.from({length:Math.floor(L/2)},(_,i)=>[0,i+1,2*(i+1),3*(i+1)]),2*L);
 if(Math.max(...sums(Z,Z).values())!==4||[...sums(Z,Z,BigInt(L)).values()].filter(x=>x===3).length!==2*Math.floor(L/2))throw Error(L);
}
console.log(checks);
~~~
