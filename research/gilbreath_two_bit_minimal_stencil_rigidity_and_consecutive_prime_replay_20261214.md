# Four-label genuine folds: a product stencil, or a cubic at adjacent binary bits

[Ramanujan's sharp signed-Lucas construction](https://github.com/eliottcassidy2000/math/blob/64d827cea680c365ce0ee128082c24e6f6928c95/research/ramanujan_gilbreath_exact_fold_sparsity_signed_lucas_all_depths.md) gives the minimum support of a strict fold on increasing integer labels at every depth. At depths with exactly two set bits one can classify **all** minimizing coefficient polynomials, not just construct one. This also gives a clean distinction on actual consecutive-prime windows.

## Four-label rigidity

Take d=a+b where a=2^u, b=2^v and u<v. Let C(X) be the integer coefficient polynomial of an actual strict depth-d absolute-difference gate on increasing input labels. Suppose C has four nonzero coefficients. Its odd coefficients are exactly the Rule 90 stencil, so the support is {0,a,b,a+b}. The endpoint coefficients A and D at 0 and a+b are each ±1 (each extreme has one ancestry path). Write B and C_b for the two interior coefficients.

The map kills a constant trend by difference. It also kills a linear trend in its affine chamber: the first comparison row on increasing labels is positive, so a small added affine trend adds the same constant to every first gap and cancels in the second round. Consequently

    B+C_b=−A−D,
    aB+bC_b=−(a+b)D,
    B=(−bA+aD)/(b−a),   C_b=(aA−bD)/(b−a).

If D=A this is exactly A times (1−X^a)(1−X^b). If D=−A, the interior magnitudes are (a+b)/(b−a)=(2^(v−u)+1)/(2^(v−u)−1). The odd denominator divides two only when v−u=1. Thus **nonadjacent bits force the canonical product up to sign**. At adjacent bits the only other possibility is **±(1−X^a)^3**. This is an integer rigidity statement; the two choices at adjacent bits reduce to the identical Rule 90 support, so binary output alone cannot distinguish them.

The cubic is not just an algebraic candidate. At depth three the positive gaps (2,4,8) realize the third difference stencil on increasing labels. To double a strict realization with gap tape A, interleave its complemented low copy C−A (choose C>max A) with a high scaled copy K A. Pick K large enough that every high descendant exceeds every low descendant. Each paired fold decimates onto its two parity tapes, because the middle extremum cancels. At the final comparison the complemented gradients have the opposite sign to the high gradients and are subtracted; the resulting gap polynomial is (1+X)Q(X²) when Q was the old gap polynomial. Multiplying by X−1 to read labels gives the old label polynomial at X². Repeating realizes the cubic at every d=3·2^u. Positive scaling and translation preserve the strict chamber.

## What is attained on consecutive primes

An exact scan of consecutive odd primes through 30,000,000 found the following. "Strict" means the entire dependency cone has no ties. The search includes all actual windows fitting inside that prime range. Thus a larger observed minimum is only a finite restriction, not a new universal lower bound.

| Depth | Strict windows | Smallest observed support | Count at that support | Count with the canonical stencil up to sign |
|---:|---:|---:|---:|---:|
| 4 | 1,181,343 | 3 | 209,969 | 209,969 |
| 5 | 777,842 | 4 | 196,593 | 196,593 |
| 6 | 435,413 | 4 | 16,954 | 12,035 |
| 7 | 202,114 | 8 | 202,114 | 13,188 |
| 8 | 78,883 | 3 | 57 | 57 |
| 9 | 25,646 | 4 | 391 | 391 |
| 10 | 6,996 | 5 | 7 | 0 |
| 11 | 1,611 | 8 | 34 | 7 |
| 12 | 305 | 7 | 3 | 0 |

At depth six the other **4,919** minimal windows have the cubic, and the first is the packet from 4721 through 4783. The first canonical packet is 11087–11149. In the scan the first three-label depth-eight packet is 1124303–1124437, and the first canonical depth-eleven packet is 12027053–12027293. The depth-ten support-five observation is finite only; the product stencil at depth ten still exists on strict increasing integer tapes.

**Conditional arithmetic transfer.** Any strict finite increasing integer tape realizing one of these stencils can be positively scaled by a primorial covering primes at most its label count. Its offset set is then admissible: for a smaller prime all offsets are zero, and for a larger prime there are not enough offsets to cover its residues. Under the affine prime-tuples conjecture this tape can be translated to consecutive primes, by assigning each undesired intervening offset a distinct auxiliary prime larger than the span to make it composite. The desired affine forms remain admissible at the auxiliary primes. This is conditional and does not replace the explicit finite witnesses above.

This distinguishes the signed linear label read from its binary address, as in the [staircase address/survival split](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-staircase-address-survival.md). In particular it is not a proof of height one on the prime-2 wall or of sign availability on all actual prime windows.

## Chan–Pak marked clock: the two actual-prime depth-six stencils reverse rank

Apply [Ramanujan's intrinsic outdegree-rise/no-return transfer](https://github.com/eliottcassidy2000/math/blob/5a6d98da8dbb4f78079d4af851171797c77ca585/research/ramanujan_chan_pak_rule90_integer_lift_signed_clock_rank.md). The two adjacent-bit extremizers have weight lists (a,2a) and (a,a,a). After the specified integer normalization, their polynomials are P=(1−X^a)(1−X^(2a)) and C=(1−X^a)^3, identical over F₂. This uses two versus three marked blocks, so there is no claim of equal unmarked counts across those block counts.

For odd p write the clock length m=p^v u with p∤u, and put g=gcd(a,u), G=gcd(2a,u). The roots of X^u−1 shared with X^a−1 are g in number, and there are G−g additional roots shared with X^(2a)−1. Thus P has nullity g·min(p^v,2)+(G−g), while C has nullity g·min(p^v,3). When p∤m and G>g the product has strictly lower rank; when p|m and G=g the cubic has strictly lower rank. The other cases tie since a is a power of two. In particular over F₃ the stencils attained by the two genuine depth-six prime packets have ranks (0,2) on the four-clock and (1,0) on the three-clock. This gives two transfers for the same binary read with an exact signed rank reversal. It does not give an ordinary-count selector, a shtuka descent, or a bound on the prime wall.

## Replay

Build a strictness flag recursively for each node, and transpose the actual signed difference updates to read coefficients only for strict cones. No signs are assigned by hand.

~~~js

function primeList(lim){const c=new Uint8Array(lim+1),p=[];for(let x=2;x<=lim;x++)if(!c[x]){p.push(x);for(let y=x*x;y<=lim;y+=x)c[y]=1;}return p;}
function A(sign,i,d){
 let v=[1];for(let t=d;t>0;t--){
  const u=Array(v.length+1).fill(0),row=sign[t-1];
  for(let j=0;j<v.length;j++){let a=v[j]*row[i+j];u[j]-=a;u[j+1]+=a;}v=u;
 }return v;
}
function target(d){
 const p=Array(d+1).fill(0);if(d>=2&&!(d&(d-1))){p[0]=p[d]=1;p[d/2]=-2;return p;}
 p[0]=1;for(let a=1;a<=d;a*=2)if(d&a)for(let i=d;i>=0;i--)p[i]=(i>=a?p[i-a]:0)-p[i];
 return p;
}
function scan(lim,D){
 const p=primeList(lim).slice(1),sign=[],res=[];
 let y=Int32Array.from(p),ok=new Uint8Array(p.length);ok.fill(1);
 for(let d=1;d<=D;d++){
  const sg=new Int8Array(p.length-d),z=new Int32Array(sg.length),good=new Uint8Array(sg.length),want=target(d);
  sign.push(sg);let total=0,min=Infinity,minCount=0,iso=0,first,exact;
  for(let i=0;i<sg.length;i++){
   const a=y[i+1]-y[i];z[i]=Math.abs(a);sg[i]=Math.sign(a);
   good[i]=+(a!==0&&ok[i]&&ok[i+1]);if(!good[i])continue;total++;
   const v=A(sign,i,d),sz=v.filter(x=>x!==0).length;
   if(sz<min){min=sz;minCount=0;first=[p[i],p[i+d],v];}
   if(sz===min)minCount++;
   if(v.every((x,j)=>x*want[0]===v[0]*want[j])){iso++;if(!exact)exact=[p[i],p[i+d]];}
  }
  res.push([d,total,min,minCount,first,iso,exact]);y=z;ok=good;if(!total)break;
 }
 return res;
}
const s=scan(30000000,20);
const expected=[[4,1181343,3,209969,209969],[5,777842,4,196593,196593],
 [6,435413,4,16954,12035],[7,202114,8,202114,13188],
 [8,78883,3,57,57],[9,25646,4,391,391],[10,6996,5,7,0],
 [11,1611,8,34,7],[12,305,7,3,0]];
for(const [d,n,k,b,e] of expected){
 const a=s[d-1];if([a[0],a[1],a[2],a[3],a[5]].join()!==[d,n,k,b,e].join())throw Error(JSON.stringify(a));
}
console.log(s);
~~~
