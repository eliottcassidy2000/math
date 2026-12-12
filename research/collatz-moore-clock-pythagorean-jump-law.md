# The Pythagorean jump law on the odd Moore clock

There is a precise bridge between three roles for 27. The **Collatz seed** 27 has its third odd shortcut at tick 4 and first descent at tick 59. The **modulus** 27 gives a nine-vertex odd Moore clock after folding signs. The **27-vertex** odd Moore clock is the next level, from modulus 81. Primitive right triangles select an explicit binary adjacency matrix on both clocks.

## The clock and the obstruction to transporting the odd step

For k≥2 let U_k=(Z/3^k)×/{±1}. Give a class [x] a clockwise step to [2x]. This is a cycle of length 3^(k−1): 4 has order 3^(k−1) modulo 3^k, by v₃(4^j−1)=1+v₃(j) for j≠0, and 2 has order double that since it is −1 modulo 3. In particular [2] generates U_k. Counting distinct vertices out to diameter d in a graph of degree two gives 1+2d, attained by this odd cycle. The maps U_(k+1)→U_k are three-sheeted cycle covers, now furnished with an actual arithmetic coordinate; compare the archive's [pentagonal Moore and Collatz clocks](https://github.com/eliottcassidy2000/math/blob/673dbbbe00251501615b08782c27bc84e3fd5700/05-knowledge/results/pentagonal_moore_collatz_tournament_20261209/README.md).

The even shortcut E(x)=x/2 walks counterclockwise on U_k. The odd shortcut O(x)=(3x+1)/2 does **not** descend after folding signs: O(1)=2 and O(−1)=−1 are in distinct classes for k≥2. Before folding, any marked branch word with t odd steps and length n is affine with multiplier 3^t/2^n. Therefore it forgets its initial residue mod 3^k exactly when t≥k. Branch words here are prescribed; this does not say that knowing a residue mod 27 predicts the next parity of an integer. For the [normalized Collatz convention](https://arxiv.org/abs/2111.02635) the seed 27 begins 27→41→62→31→47, so the word **O O E O** already resets mod 27 to 20. It first goes below 27 at 23, after 59 shortcuts (37 odd). Reset and descent are different events.

## Exact jumps for primitive triples

Let d²+ℓ²=h² be primitive with d the leg divisible by 3, and e=v₃(d)≥1. Such a leg is unique, since the only squares mod 3 are 0 and 1 and primitiveness precludes both legs being divisible by 3. Let j be the unique clockwise displacement from [ℓ] to [h] in U_k. Then

    j = 0 mod 3^(k−1)                 if k≤2e;
    j = 3^(2e−1) mod 3^(2e)          if k>2e.

Indeed h²/ℓ² = 1+(d/ℓ)², so the first possible nonconstant 3-adic digit of this square ratio is a 1 at position 2e. Also 4^(3^r) ≡ 1+3^(r+1) mod 3^(r+2), by induction from 4=1+3. Comparing 4^j with the square ratio proves both the valuation and the signed leading digit of j, not just its distance from zero.

**All the listed jumps occur at every finite precision.** For k>2e choose any such j and the representative r of [2^j] with r≡1 mod3. Then (r−1)/(r+1) has valuation 2e and unit part ≡1 mod3; lift a square root of the unit part starting at 1 modulo 3. Choose a positive even n representing the resulting square root t modulo 3^k, and an odd m>n of the form 1+2·3^k n b. Then gcd(m,n)=1 and n/m≡t. The primitive Euclid triple with d=2mn gives h/ℓ=(1+t²)/(1−t²)=r mod 3^k. If k≤2e, simply choose n with valuation e and m as above. This is a different bridge from the archive's [Pythagorean 27-site planar metric projection](https://github.com/eliottcassidy2000/math/blob/673dbbbe00251501615b08782c27bc84e3fd5700/05-knowledge/results/pythagorean_27_recurrence_crossover_brouwer_moore_transport_20261209.md): the retained datum here is a signed arithmetic jump, not a Euclidean edge.

## The binary square matrix on 27 clock sites

At modulus 27 the nonzero jump is only +3 on C₉. It draws three directed triangles. At modulus 81 the nonzero jumps on C₂₇ are +3,+12,+21. Write D for the clockwise shift matrix. The Pythagorean relation therefore has the binary adjacency matrix

    B = D³(I + D⁹ + D¹⁸).

There are three components, indexed by the clock coordinate modulo 3. Each is a directed triangle with every vertex replaced by a fiber of size 3 and all nine arcs installed between successive fibers. No orientations are specified inside a fiber or between different components, so B is not itself a tournament. On vectors constant on the nine fibers B/3 is a permutation consisting of three directed triangles; on fiber-sum-zero vectors B vanishes. Thus its rank is nine and B³ = 9(I+D⁹+D¹⁸). The actual 27-vertex tournament analogue is a completion with additional choices, not the involution that would erase the sign needed by O.

## Replay

```js
function replay(){
 const gcd=(a,b)=>b?gcd(b,a%b):a, mod=(x,q)=>(x%q+q)%q;
 const rows=[];
 for(let k=2;k<=6;k++){
  const q=3**k,N=q/3,L=new Map;let b=1;
  for(let j=0;j<N;j++,b=b*2%q){L.set(b,j);L.set(q-b,j);}
  if(L.size!==2*N||b!==q-1)throw Error("clock order");
  const actual=new Set, expected=new Set([0]);
  for(let m=2;m<=200;m++)for(let n=1;n<m;n++){
   if((m+n)%2===0||gcd(m,n)!==1)continue;
   const c=m*m+n*n,legs=[m*m-n*n,2*m*n],l=legs.find(a=>a%3!==0),d=legs.find(a=>a%3===0);
   let e=0,z=d;while(z%3===0){z/=3;e++;}
   const j=mod(L.get(mod(c,q))-L.get(mod(l,q)),N);
   if(2*e>=k?j!==0:j%(3**(2*e))!==3**(2*e-1))throw Error("wrong jump");
   actual.add(j);
  }
  for(let e=1;2*e<k;e++)for(let j=3**(2*e-1);j<N;j+=3**(2*e))expected.add(j);
  if(actual.size!==expected.size||[...actual].some(j=>!expected.has(j)))throw Error("finite set check");
  rows.push([q,N,[...actual].sort((a,b)=>a-b)]);
 }
 let x=27,n=0,odds=0,firstBelow=0,thirdOdd=0,reset=Array.from({length:27},(_,i)=>i);
 for(;!firstBelow;){
   const p=x%2;x=p?(3*x+1)/2:x/2;n++;odds+=p;
   if(!thirdOdd)reset=reset.map(y=>mod((p?3*y+1:y)*14,27));
   if(odds===3&&!thirdOdd)thirdOdd=n;
   if(x<27)firstBelow=n;
 }
 return {rows,firstBelow,thirdOdd,descendsTo:x,odds,reset:[...new Set(reset)]};
}
const z=replay();
if(z.firstBelow!==59||z.thirdOdd!==4||z.descendsTo!==23||z.odds!==37||
 JSON.stringify(z.reset)!=="[20]"||JSON.stringify(z.rows[1])!=="[27,9,[0,3]]"||
 JSON.stringify(z.rows[2])!=="[81,27,[0,3,12,21]]")throw Error(JSON.stringify(z));
console.log(z);
```

## Transport to the actual inverse clock and elliptic table

[The independent 27-state inverse-clock construction](https://app.slack.com/archives/C0CR5PHT4LR/p1797097709533359) starts from 27→41. Its odd predecessors of 41 are n_j=(82·4^j−1)/3. Then [3n_j+1]=[2]^(2j) modulo 81. Therefore the three Pythagorean moves +3,+12,+21 of the clockwise Moore coordinate become **+15,+6,+24** in the inverse predecessor index (multiply by 2⁻¹ modulo 27). This comparison is with the inverse phase index, not with a time step along the forward excursion.

The same clock goes into the elliptic group in that construction. Independently counted below, E: y²=x³+x²−θ over F₂₇, θ³=θ+1, has 27 points and P=(1+θ,1+θ+θ²) has order 27. Send clock coordinate j to jP. The **Pythagorean edge relation is exactly the difference-table test**

    B(U,V) = 1 iff V−U ∈ 3P + E(F₂₇)[3].

In particular it is a rational 3-torsion coset, not a test on the affine x-coordinate of an elliptic point. The image under multiplication by 3 of this coset is the single point 9P. Conversely an edge is precisely the pullback of translation by 9P on the image of [3], which explains the nine-fiber compression. Nothing here turns arbitrary point addition into a Collatz odd shortcut.

```js
function elliptic(){
 const V=Array.from({length:27},(_,i)=>[i%3,Math.floor(i/3)%3,Math.floor(i/9)]);
 const mod=x=>(x%3+3)%3, enc=z=>z.reduce((s,a,i)=>s+mod(a)*3**i,0);
 const add=(a,b)=>enc(V[a].map((x,i)=>x+V[b][i])), sub=(a,b)=>enc(V[a].map((x,i)=>x-V[b][i]));
 function mul(a,b){const c=Array(5).fill(0);for(let i=0;i<3;i++)for(let j=0;j<3;j++)c[i+j]+=V[a][i]*V[b][j];
  for(let i=4;i>=3;i--){c[i-2]+=c[i];c[i-3]+=c[i];}return enc(c.slice(0,3));}

 const inv=x=>{for(let j=1;j<27;j++)if(mul(x,j)===1)return j;throw Error("inv");};
 const sq=x=>mul(x,x), neg=x=>sub(0,x), cube=x=>mul(x,sq(x));
 const pts=[null];
 for(let x=0;x<27;x++)for(let y=0;y<27;y++)if(sq(y)===sub(add(cube(x),sq(x)),3))pts.push([x,y]);
 function plus(A,B){
  if(!A)return B;if(!B)return A;const [x,y]=A,[z,w]=B;
  if(x===z&&add(y,w)===0)return null;
  const m=x===z?mul(x,inv(y)):mul(sub(w,y),inv(sub(z,x)));
  const u=sub(sub(sub(sq(m),1),x),z),v=sub(mul(m,sub(x,u)),y);return [u,v];
 }
 const A=[4,13], words=[null];
 for(let j=1;j<=27;j++)words.push(plus(words[j-1],A));
 return {points:pts.length, distinct:new Set(words.slice(0,27).map(String)).size, ninth:words[9], final:words[27],deltas:[3,12,21].map(j=>words[j])};
}
const Echeck=elliptic();
if(Echeck.points!==27||Echeck.distinct!==27||Echeck.final!==null||
 JSON.stringify(Echeck.deltas)!=="[[17,5],[7,8],[19,7]]")throw Error(JSON.stringify(Echeck));
console.log(Echeck);
```
