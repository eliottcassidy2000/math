# Binary cubic norm classes: exact lines and maximal planes beyond interpolation

The [norm-class read bank](https://app.slack.com/archives/C0CR5PHT4LR/p1797024918996509) has sharp denominator q. Its [subfield-spread classification](https://app.slack.com/archives/C0CR5PHT4LR/p1797024953651509) assumes the relative degree r is at most q. Already at q=2, r=3 that hypothesis is sharp for *lines*, while the first possible higher flats still obey a subfield rule. The following is an exact geometry of the same read bank, not another denominator calculation.

Let E=F_Q with Q=2^m, K=F_{Q³}, and use the marked class D={w:N_{K/E}(w)=1}. Since the base field is binary, projective points are literal nonzero vectors. Each point of D lies on exactly Q lines in D when m is even, or Q+1 when m is odd. Hence the total number of lines is

    (Q²+Q+1)(Q+1_{m odd})/3.

There is no contained flat of vector dimension more than three. The contained three-spaces are exactly xF₈ (nonzero vectors only in D), x in D, if 3 does not divide m. They partition D in that case. If 3 divides m there are **no planes** but still lines through every point. These statements transport to any other nonzero norm class by scaling.

## Counting the lines via a cyclic fractional map

Multiplication by D is transitive, so count lines through 1. Such a line is the set {1,w,w+1}, with w≠0,1 and both new norms one. For w in E this requires w³=(w+1)³=1. It gives the two roots of X²+X+1 when m is even and none when m is odd. Call this count f.

For w outside E the minimal polynomial over E is cubic, with constant term N(w)=1 and value at 1 equal to N(w+1)=1. Accordingly it is

    P_a(X)=X³+aX²+(a+1)X+1,     a∈E.

A root x in E is never 0 or 1 and is equivalent to a=Φ(x)=(x³+x+1)/(x²+x). The map Φ is invariant under the order-three fractional action T(x)=1/(x+1) on E minus {0,1}. An orbit of size three fills the three roots of its polynomial; a fixed point is a root of X²+X+1 and maps to itself, with P_x(X)=(X+x)³ there. Thus distinct orbits give distinct image values. There are (Q−2−f)/3+f reducible P_a, and all other P_a are irreducible cubics contributing three distinct w in K. Including the f earlier solutions, the number of eligible w is 2Q+2−f. Divide by two for the interchange w↔w+1. In particular m=3 gives nine lines through 1 even though the maximal coprime divisor of r in the interpolation rule was only one.

## Classifying the planes

The norm is a cubic polynomial over E in any additive coordinates. On a binary k-space contained in D apart from zero, its restriction as a multilinear Boolean polynomial is the indicator of the nonzero words, which has degree k (the top coefficient is 1). Thus k≤3.

Suppose S is a contained three-space normalized to contain 1. Its intersection with E has at most three nonzero points by the cubic-root observation. Of the three lines of S through 1, at least two therefore lie outside E. On each such line we may orient its mark a so that a^Q=T(a): the two nontrivial roots of P_a along the fractional orbit have this orientation or its inverse, and replacing a by a+1 exchanges the orientations. Choose two such marks a,b on distinct lines.

The ratio u=a/b is itself an eligible mark, since all of a,b,a+b have norm one. For any such mark u, either u^Q=T(u) or u^Q=T⁻¹(u), also allowing the fixed marks in E. On the other hand, u^Q=(b+1)/(a+1). Substituting T(u)=b/(a+b) gives a=b²; substituting T⁻¹(u)=(a+b)/a gives b=a². Swap the labels if necessary so b=a². Now s=a+a² is another eligible mark. Since s^Q=s/(a³+s+1), the two orientations imply respectively

    a⁴+a³+a²+1 = (a+1)(a³+a+1) = 0,
    a⁵+a⁴+a³+1 = (a+1)²(a³+a²+1) = 0.

The two cubics on the right are irreducible over F₂, and a≠1. Thus a∈F₈; the independent vectors 1,a,a² span F₈, so S=F₈. This is indeed a norm-one plane when 3∤m, because E-Frobenius then cycles all conjugates of an F₈ label and their norm to F₂ is 1. If 3|m then F₈ is inside E and its relative norm is the cube, so it is not a norm-one plane. The translates xF₈ when permitted are disjoint as multiplicative cosets on their nonzero vectors.

## Exact finite-field replay

This checks the line and plane conclusions at m=1,…,4, including the examples with no planes. It also verifies the defining binary field polynomials by cycling through every nonzero residue.

```js
function census(m,r,f){
 const q=2,n=m*r,size=1<<n;
 function mul(a,b){
  let v=0;while(b){if(b&1)v^=a;b>>=1;a<<=1;if(a&size)a^=f;}return v;
 }
 function pow(a,n){let b=1;while(n){if(n&1)b=mul(b,a);a=mul(a,a);n>>=1;}return b;}
 // Verify that 2 cycles over every nonzero residue: this also proves the field polynomial irreducible.
 const seen=new Uint8Array(size);let a=1;
 for(let j=0;j<size-1;j++){if(!a||seen[a])throw Error("not primitive");seen[a]=1;a=mul(a,2);}
 if(a!==1)throw Error("cycle");
 const D=(size-1)/((1<<m)-1);
 const gcd=(a,b)=>b?gcd(b,a%b):a;
 let s=r;for(let g=gcd(s,m);g>1;g=gcd(s,m))s/=g;
 const good=[],extra=[];
 for(let w=2;w<size;w++)if(pow(w,D)===1&&pow(w^1,D)===1){
  good.push(w);if(pow(w,1<<s)!==w)extra.push(w);
 }
 if(r<=2&&(extra.length||good.length!==(1<<s)-2))throw Error("flat classification");
 const planes=new Set;
 if(r===3)for(const a of good)for(const b of good)if(a!==b&&a!==(b^1)){
  const P=[0,1,a,b,a^1,b^1,a^b,a^b^1].sort((x,y)=>x-y);
  if(P.slice(1).every(v=>pow(v,D)===1))planes.add(P.join(","));
 }
 return {m,r,f,s,count:good.length,extras:extra.length,first:extra[0],planes:[...planes]};
}
const out=[[2,2,19],[3,2,67],[1,3,11],[2,3,67],[3,3,529],[4,3,4179]].map(x=>census(...x));
for(const a of out)if(a.r===3){
 if(a.count!==2*(2**a.m+(a.m%2))||a.planes.length!==+(a.m%3!==0))throw Error(JSON.stringify(a));
}
console.log(out);
```

Archive links: [the Pell norm ranks](https://github.com/eliottcassidy2000/math/commit/3210bed43e1a2f916e6fa7bc143904ae0b8b5fc8) separate a field label from return order; the [Berggren sibling test](https://github.com/eliottcassidy2000/math/commit/32332c0588dddf9367cff23efc4091dbc4b72604) suggests looking at a marked point and its translated neighbor together; and the [Frobenius secant-depth comparison](https://github.com/eliottcassidy2000/math/commit/398ca479e2d097a7bbfc5c78ebadd85a15e5c15) motivates retaining the fractional conjugate orientation.
