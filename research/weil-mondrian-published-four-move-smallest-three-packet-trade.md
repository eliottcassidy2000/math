# A smallest three-packet trade in the published square–hexagon dissection

[Erdős's prism rigidity](https://github.com/eliottcassidy2000/math/blob/ed95fcca3d6b22e73dea5c799baa47d80c7883bd/research/erdos-mondrian-four-prism-moves-must-be-horizontal.md) says four optimal prism displacements must be horizontal after aligning heights. It does not make the colored pieces rigid. At the fixed placements and moves in the [published four-translation dissection](https://github.com/kanicoro0/regular-polygon-four-translations), there is an exact local switch on three positive-area packets. It preserves the four translations and every color's total area. It also gives obliquely cut prism dissections with those same four horizontal moves.

## An explicit positive-area switch

Write A,B,C,D for the four shift vectors in the paper. Take the closed patch [0.70,0.72]×[−0.285,−0.265] in its Cartesian coordinates. The three source patches are this patch itself, its translate by B−C, and its translate by A−C. The interval certificate below places them strictly inside the paper's source triangles A(28,45,40), C(28,41,37), and B(9,21,12), respectively. Hence positive area, not just a boundary coincidence, is involved.

For each p in the patch the three old sources p, p+B−C, p+A−C use A,C,B. Change those labels to B,A,C. Their new targets are exactly the old targets in the order second, third, first. This is a six-edge alternating cycle in the bipartite source-target incidence graph. The three source patches are disjoint; their old targets are disjoint by the certificate of the original dissection. The same argument works for any closed polygonal subpatch (take closures after removing its interior). Each involved color loses and gains one translate of the same patch; D is untouched.

For height h, do the trade only over the part of the patch cylinder with 0<=z<=h(1/2+x−0.71), using the common original patch coordinate x before its translates. This has an oblique top inside the prism, and the three affected source packets at each level remain translates. It gives a polyhedral dissection whose colored pieces are not the extrusion of a single planar assignment, even though its moves are horizontal.

## Why two packets cannot do it

The three differences A−B, C−B, D−B are rationally independent. In the notation w=√(2√3−3), the first and third have horizontal components −3/4 and 3/4, and their vertical parts in the plane are √3w/4 and 3√3w/4. The middle is vertical in the plane with component √3(w−1)/2. A rational relation first makes the coefficients of A−B and D−B equal, and then irrationality of w forces all coefficients to vanish.

If two distinct source points exchange their old targets, with original labels a,b and new labels c,d, one must have v_c+v_d=v_a+v_b. Rational independence makes the two multisets of labels equal. Leaving the order unchanged would identify the two old targets; reversing it would identify the two sources. Both are impossible. A one-packet reassignment cannot keep its target either. Thus three is the smallest finite permutation of old targets that changes a legal assignment in this bank. This does not classify infinite rearrangements or all four-move banks.

The construction reconciles [the unique-move patches](https://github.com/eliottcassidy2000/abstract-structures/blob/c250a2647b68c3c36beed345c7b8337015d8018c/concepts/tiling-geometry/published-four-move-prism-vertical-rigidity.md) with flexibility elsewhere: those patches constrain the allowed vectors, not all their assignments. The exact three-packet cycle is the discrete switch; it does not create the angular defect of the Petersen quotient, any more than a Mondrian tile's equal area alone fixes its shape.

## Rational interval certificate

The constants and line equations are from the manuscript's [construction data](https://github.com/kanicoro0/regular-polygon-four-translations/blob/main/construction/lines.txt) and [triangle list](https://github.com/kanicoro0/regular-polygon-four-translations/blob/main/construction/triangles.txt). All intervals below use outward integer rounding with denominator 10^12. The check evaluates the nine oriented triangle-side determinants on the entire rectangle, not just its center.

```js
const K=10n**12n,I=x=>[BigInt(x)*K,BigInt(x)*K],rng=(a,b)=>[BigInt(a),BigInt(b)],Z=I(0);
const fl=(p,q)=>{if(q<0n)return fl(-p,-q);let t=p/q;return p<0n&&p%q?t-1n:t;};
const ce=(p,q)=>-fl(-p,q);
const neg=([a,b])=>[-b,-a],add=([a,b],[c,d])=>[a+c,b+d],sub=(a,b)=>add(a,neg(b));
function spread(A,B,op){
 const lo=[],hi=[];for(const a of A)for(const b of B){const [p,q]=op(a,b);lo.push(fl(p,q));hi.push(ce(p,q));}
 return [lo.reduce((a,b)=>a<b?a:b),hi.reduce((a,b)=>a>b?a:b)];
}
const mul=(a,b)=>spread(a,b,(x,y)=>[x*y,K]),div=(a,b)=>{if(b[0]<=0n&&b[1]>=0n)throw Error("division");return spread(a,b,(x,y)=>[x*K,y]);};
const S=rng(1732050807568n,1732050807570n),W=rng(681250038631n,681250038635n);
if(S[0]*S[0]>=3n*K*K||S[1]*S[1]<=3n*K*K)throw Error("S");
if(W[0]*W[0]>=(2n*S[0]-3n*K)*K||W[1]*W[1]<=(2n*S[1]-3n*K)*K)throw Error("W");
const M=(n,a)=>mul(I(n),a),q=(n,d)=>div(I(n),I(d));
const tau=sub(I(3),div(M(13,W),add(I(3),W))),SW=mul(S,W);
const F={X:[I(4),Z,Z],Y:[neg(M(2,div(W,I(3)))),M(2,div(S,I(3))),Z],
  U:[M(2,S),M(2,W),neg(tau)],Z:[Z,M(4,S),Z],P:[I(12),M(4,S),Z],M:[I(-12),M(4,S),Z]};
const T={
 28:[["Z",sub(I(6),M(13,W))],["M",M(-13,W)]],
 45:[["Y",I(-1)],["U",I(3)]],
 40:[["U",sub(sub(I(15),M(6,S)),M(2,SW))],["M",sub(I(-6),M(7,W))]],
 41:[["U",sub(sub(I(9),M(3,S)),SW)],["M",M(-13,W)]],
 37:[["Y",Z],["U",sub(sub(I(9),M(3,S)),SW)]],
 9:[["X",I(-1)],["P",sub(I(3),M(10,W))]],
 21:[["U",sub(sub(I(12),M(6,S)),SW)],["M",sub(I(9),M(10,W))]],
 12:[["X",I(-1)],["Y",I(1)]],
};
function vert(i){
 const [[A,u],[B,v]]=T[i],[a,b,h]=F[A],[c,d,j]=F[B],p=sub(u,h),r=sub(v,j),den=sub(mul(a,d),mul(b,c));
 return [div(sub(mul(p,d),mul(b,r)),den),div(sub(mul(a,r),mul(p,c)),den)];
}
const pt=[rng(700000000000n,720000000000n),rng(-285000000000n,-265000000000n)];
const A=[q(-3,4),div(mul(S,sub(M(10,W),I(6))),I(12))],
 B=[Z,div(mul(S,sub(M(7,W),I(6))),I(12))],
 C=[Z,div(mul(S,sub(M(13,W),I(12))),I(12))];
const shift=(p,u,v)=>p.map((x,i)=>add(x,sub(u[i],v[i])));
const P=[pt,shift(pt,B,C),shift(pt,A,C)],J=[[28,45,40],[28,41,37],[9,21,12]];
const chk=P.map((p,i)=>J[i].map((j,k)=>{
 const a=vert(j),b=vert(J[i][(k+1)%3]);
 const d=sub(mul(sub(b[0],a[0]),sub(p[1],a[1])),mul(sub(b[1],a[1]),sub(p[0],a[0])));
 if(d[0]<=0n)throw Error("not interior");return String(d[0]);
}));

console.log(chk);
```
