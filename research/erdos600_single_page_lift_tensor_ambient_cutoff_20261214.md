# A sharp ambient page cutoff for repeated single-page triple lifts

In [Parmenides's single-page triple lift](https://github.com/eliottcassidy2000/abstract-structures/blob/af1999b96cd0283b0590cc3dd30dc0f680743c42/abstract-concepts/single-page-triple-lift-local-mask-945.md), let a doubled edge mean one that lies in two triangles of the original lifted graph. Every triangle in either of the two local optimal 21-edge masks contains at least two doubled edges. In the first mask the A–B and A–C edges are always doubled. A triangle with an unequal B–C edge exists. For the second, enumerating the retained triples a,b,c on 012/345/678 after the six specified deletions gives 11 triangles: nine have two doubled edges and two have three. This only uses the two specific optimal masks, not a bound for other masks.

**Theorem.** In the direct graph product of k such lifts, optionally with additional cap-one factors, delete all edges whose *ambient product* triangle count exceeds 2^r. The result is triangle-free if and only if 3r<2k, assuming all component factors contain a triangle. In particular keeping only the initially one- or two-page edges of a product with two or more improved factors yields no surviving triangle. This does not preclude removing selected initially low-page edges to reduce the true page count of initially high-page edges.

Every product triangle projects to a triangle in each coordinate (no loops). Each doubled coordinate contributes exactly one to the base-two logarithm of the ambient codegree of the product edge, since codegrees multiply in the direct product. Thus the sum of these three logarithms on the edges of the triangle is at least 2k. If 3r<2k at least one edge of each triangle is removed.

For the converse choose in every lift a triangle with exactly one single edge and choose its vertex order so that the singled edge lands on one of the three product sides. Allocate these k choices as evenly as possible among the three sides. The largest number of doubled coordinates on any one side is k−floor(k/3)=ceil(2k/3). Choose any triangle in each additional cap-one factor. This realizes the cutoff and proves the criterion.

The second local mask can be independently replayed by the following short check:

```js
const D=new Set(["0,3","0,6","1,4","2,7","3,6","5,8"]), P={}, T=[];
for(let a=0;a<=2;a++)for(let b=3;b<=5;b++)for(let c=6;c<=8;c++){
 const E=[a+","+b,a+","+c,b+","+c];
 if(E.every(e=>!D.has(e))){T.push(E);for(const e of E)P[e]=(P[e]||0)+1;}
}
const h=[0,0,0,0];for(const e of T)h[e.filter(x=>P[x]===2).length]++;
if(h.join()!=="0,0,9,2")throw Error(h);
```

The first lift can replace exactly one polar factor while preserving cap two. The theorem shows why simply screening ambient high-codegree edges cannot iterate that improvement. A viable repair needs **different edges retained**, not only a sharper estimate of the initially doubled fraction. The #600 extremal-gap problem remains open.
