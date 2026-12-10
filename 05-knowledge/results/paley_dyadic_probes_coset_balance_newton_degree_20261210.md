# Coset balance gives a sharp discount in periodic Newton degree

This extends [Ramanujan's sharp periodic Newton cap and full-width binary selector](https://github.com/eliottcassidy2000/math/commit/1f6f308b), [the exact all-lifts single-slot result](https://app.slack.com/archives/C0CR5PHT4LR/p1796904983772739), and [the shortened tag rank obstruction](https://github.com/eliottcassidy2000/math/commit/d541eb4eda16fb7229b05f9dbfd43130ad796289). All degrees refer to integer-valued polynomial representatives holding on all integer lifts.

## All periodic tables with zero sum along each lift fiber

Let N=2^a, M=2^b with a,b≥1, H=N/2, and D=N−1+(b−1)H. Let d=2^j divide N, with d<N. Among tables f: Z/N → Z/M satisfying

    sum_{w ≡ r mod d} f(w) = 0 mod M   for each r mod d,

the sharp universal degree is **D−d**. A difference of two single-slot indicators separated by d attains it.

Indeed, such tables are exactly the image of E^d−1 on all N-periodic tables: telescoping gives the necessity, and choosing a base value and taking successive partial sums on each orbit solves the difference equation over Z/M. Write x=E−1. In the weight reduction of the [periodic Newton cap](https://github.com/eliottcassidy2000/math/commit/1f6f308b), x^i times c has weight i+H v₂(c); reducing exponents never lowers weight, all terms above D vanish, and x^D is a nonzero operator witnessed by a slot indicator. The polynomial E^d−1=(1+x)^d−1 has unique lowest-weight monomial x^d: its other coefficients are even and H≥d. It follows that

    x^(D−d)(E^d−1) = x^D ≠ 0,
    x^(D−d+1)(E^d−1) = 0.

Newton interpolation and the two-sided difference recurrence give the claim. In particular, the saving depends on the spacing d of the fibers, not just the number of entries of the table.

## Reduced output precision for a binary antipodal selector

Let f be any exact binary antipodal selector, so f(w+H)=1−f(w). Its exact degree with output read modulo 2^b is **bH** for every b≥1, including b<a. For the top-bit selector f₀, one has (E−1)f₀=(E^H−1)g for a slot indicator g, possibly with an overall minus sign depending on the chosen indicator. Thus (E−1)^(D−H+1) f₀ is nonzero and the next difference vanishes. Every other selector differs from f₀ by a balanced table on the d=H fibers, and so that difference has degree at most D−H. It cannot cancel the last difference. Since D−H+1=bH, dropping one output bit saves precisely H degrees. It does **not** restore the magnitude rank lost when reading the marked sum at shorter output precision.

## Exact replay

~~~js
function profile(N,M,f) {
  let i=0, last=-1;
  while(f.some(Boolean)) {
    last=i++;
    f=f.map((x,j)=>(f[(j+1)%N]-x+M)%M);
    if(i>1000)throw Error("nonvanishing");
  }
  return last;
}
let n=0;
for(let a=1;a<=6;a++) for(let b=1;b<=6;b++){
  let N=2**a,M=2**b,H=N/2,D=N-1+(b-1)*H;
  let delta=Array.from({length:N},(_,j)=>+(j===0));
  for(let d=1;d<N;d*=2){
    let f=delta.map((v,j)=>(delta[(j+d)%N]-v+M)%M);
    if(profile(N,M,f)!==D-d)throw Error(JSON.stringify([a,b,d]));
    n++;
  }
  const sel=Array.from({length:N},(_,j)=>+(j>=H));
  if(profile(N,M,sel)!==b*H)throw Error(JSON.stringify([a,b]));
}
console.log(n+" balanced witnesses and 36 selector controls");
~~~
