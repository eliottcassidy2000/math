# Teichmüller lifts hide the projective binary line, with an exact first-exposure census

**Result.** Extend [Euler's eleven-prime Fano carry board](https://app.slack.com/archives/C0CR5PHT4LR/p1796923421985679) to every odd r≥3. Write q=2^r. There are two cyclotomic quotient fields over Q on the same 2q−2−r marked primes whose uncut and all at-most-two-mark deletion discriminants agree, and whose quotient degrees agree after any at-most-three-mark deletion. Cutting the projective q−1 marks gives C4^(q−1−r) versus C2^(q−1−r). Among four-mark cuts entirely inside the projective points, the exact number distinguishing the degrees is

    5(q−1)(q−2)/6.

Every detecting cut doubles the image of its four marked inertias, equivalently halves the quotient degree. Exactly 4(q−1)(q−2)/6 detectors contain a collinear triple; the remaining (q−1)(q−2)/6 are four-point circuits. For r=3 all 35 four-point cuts detect, recovering Euler; for r=5 there are exactly 775.

## 1. Integral lift that charges every projective line

Let R=Z/4 and O be the degree-r unramified 2-adic coefficient ring. In a fixed R-basis of O/4, form the matrix H whose q−1 columns are the Teichmüller representatives [x] of the nonzero x∈F_q. Its reduction spans F_2^r. For any binary field elements a,b,
```
[a]+[b]=[a+b]+2[√(ab)] mod 4 .
```
To see this, write [√a]+[√b]=[√a+√b]+2z and square mod 4; the cross term is 2[√(ab)] and its sign is immaterial mod 4. Iteration gives carry √(Σ_(i<j) x_i x_j) when a list has residue sum zero, since square root is additive.

For distinct nonzero x,y, a binary line consists of x,y,x+y. Its carry is √(xy), since 2[x+y] can be absorbed in the span of the three columns. That carry is not in span_F2{x,y}: equality with x or y forces x=y, and equality with x+y forces x/y to have order three. The latter cannot occur in F_(2^r) for odd r. Thus every three-column kernel of H is even, including on the line triples. Explicitly any lift of the binary relation differs from the all-ones coefficient vector by an even vector, so it could be a genuine mod-4 relation exactly if the carry lay in the binary column span. This is the obstruction that reducing the check matrix alone cannot see.

## 2. Two fields with identical small degrees

Set m=q−1 and s=m−r. Choose a splitting of H:R^m→R^r and a map B:R^m→R^s restricting to an isomorphism on ker H. On the projective marks compare the columns (H;0) and (H;2B) in R^(r+s); append the same s lower-coordinate basis columns to each list. Both lists generate the ambient free group. Realize them as inertia images of independent degree-four cyclotomic factors at distinct rational primes congruent to 1 mod 8, as in [the cyclotomic inertia construction](https://github.com/eliottcassidy2000/math/commit/5a4b3b7f49e636c7fab94c9e23d8b780f6ed76d6).

For a cut of at most three marks, if it contains an external column then its projective part has at most two columns, independent mod 2. If it lies entirely in the projective part, the only possible H-kernel is even. In both cases the comparison term 2B does not enlarge the image order. After deleting at most two marks, the tame inertia order at any other prime is the ratio of image orders before and after adding its generator, so both the quotient degrees and every discriminant exponent agree. On the full projective cut the lower image is zero versus 2B(ker H)=2R^s, giving the stated residual groups. For a four-point subset the binary ranks are either four or three; rank three has one possible primitive relation. If it lifts, 2B reads its nonzero reduction because B is an isomorphism on ker H, so the new image exactly doubles.

## 3. Count every four-mark detector

If the set contains the line x,y,x+y, its primitive relation lifts precisely when its fourth point belongs to span{x,y,√(xy)} minus span{x,y}. These are four choices, since the carry is outside the original line span. Two different lines cannot both lie in a four-point set. There are (q−1)(q−2)/6 binary projective lines, proving the first count.

A dependent set of four not containing a line is a circuit: its four distinct nonzero points sum to zero. Fix any pair a,b of its points and divide by their nonzero sum. The circuit is then {u,u+1,v,v+1} with u∉{0,1} and v∉{0,1,u,u+1}. The carry condition, after subtracting an element of the binary span, asks for √(u²+u+v) to belong to span{1,u,v}. Checking its eight candidate values gives:
- value 0 or 1: the unordered pair {v,v+1} is {u²+u,u²+u+1};
- value u or u+1: an excluded point is repeated;
- value v: the equation v²+v=u²+u again gives an excluded point;
- value v+1: it would require v²+v=u²+u+1, impossible because absolute trace of 1 is 1 for odd r;
- value v+u or v+u+1: one of the equations v²+v=u, u+1 has solutions, exactly because these right sides have opposite trace. Its two solutions differ by 1.

Both allowed unordered pairs are valid and distinct. For the first, an excluded value would force u∈{0,1} or u²+u+1=0; the latter is impossible in odd degree. The second cannot contain 0,1,u,u+1 unless u∈{0,1}. Coincidence of the two allowed pairs would force u⁴+u to equal u or u+1, also excluded. Thus every unordered initial pair has exactly two detecting circuit completions. Each circuit is counted on six pairs, producing (q−1)(q−2)/6. Independent four-point sets contribute none.

## Exact replay

~~~js
function census(q,poly){
  const mul=(a,b)=>{let z=0;while(b){if(b&1)z^=a;b>>=1;a<<=1;if(a&q)a^=poly;}return z;};
  const sq=Array(q);for(let x=0;x<q;x++)sq[mul(x,x)]=x;
  const can=(x,S)=>{let T=new Set([0]);for(const y of S)T=new Set([...T,...[...T].map(z=>z^y)]);return T.has(x);};
  let line=0,circuit=0,hidden=0;
  for(let a=1;a<q;a++)for(let b=a+1;b<q;b++)if((a^b)>b){const c=a^b;if(can(sq[mul(a,b)],[a,b]))hidden++;}
  for(let a=1;a<q;a++)for(let b=a+1;b<q;b++)for(let c=b+1;c<q;c++)for(let d=c+1;d<q;d++){
   const A=[a,b,c,d],s=a^b^c^d;
   if(s===0){let u=0;for(let i=0;i<4;i++)for(let j=0;j<i;j++)u^=mul(A[i],A[j]);if(can(sq[u],A))circuit++;}
   else if(A.includes(s)){const L=A.filter(x=>x!==s);if(can(sq[mul(L[0],L[1])],A))line++;}
  }
  return [hidden,line,circuit];
}
for(const [q,p] of [[8,11],[32,37]]){
 const N=(q-1)*(q-2)/6;
 if(JSON.stringify(census(q,p))!==JSON.stringify([0,4*N,N]))throw Error(q);
}
~~~
