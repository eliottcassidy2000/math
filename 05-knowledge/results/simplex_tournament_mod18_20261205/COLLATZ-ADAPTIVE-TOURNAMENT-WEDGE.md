# Collatz on growing tournament wedges: a finite first-retreat theorem

**Status:** exact construction and obstruction, plus a computer-assisted first-retreat/slope agreement theorem. Not a proof that every positive integer has a first contracting prefix.

## Change the choice of size

Use the shortcut map T(x)=x/2 for x even and T(x)=(3x+1)/2 for x odd. On a framed tournament of order v, freeze the spanning path and list the free chords in increasing order of larger endpoint, then of smaller endpoint. Each smaller board is an initial segment, with capacity binom(v−1,2). The wedge (a,b), 1≤a≤b≤v−2, is chord (a−1,b+1). This is the same coordinate set as the signed-transpose product wedge for modulus 2v−3, not an identification of a modular product value with a binary orientation. See [the original one-eighth wedge](../ramanujan_collatz_eighth_wedge_20261130/README.md) and [signed count flow](ODD-TABLE-FLOWS-AND-SIGNED-LIFTS.md).

Store a chronological parity prefix in the occupied chords; mark the used length rather than interpreting padding as even steps. Minimal order for this *literal-prefix encoding* is the least v with binom(v−1,2)≥t. All 2^t prefixes occur, each on a single residue mod 2^t, so t binary slots are necessary if all possible length-t branch words must remain recoverable without other variable information. This is a worst-case bound, not the description complexity of an individual orbit. The frame is essential: forgetting it and passing to an ordinary isomorphism class need not keep the chronological buffer.

For example, the integer 19 retreats at shortcut 4 to 11 (word 1100); it takes a 5-vertex board. The integer 27 first retreats at shortcut 59 to 23, with peak 4616 for the shortcut map; it takes a 13-vertex board. A huge power of two needs only a single chord. Allocate as the search continues; do not pretend an unresolved trajectory is already known to need a finite board.

## Exact one-chord lift, including the finite caps

For a word of length t, write its affine map as (Ax+B)/D, D=2^t, A=3^s with s the number of odd slots. Store the least nonnegative address r mod D and u=T^t(r). The next bit p chooses delta=p XOR (u mod 2). Its child is
```
r' = r + delta D
u' = (3^p (u + delta A) + p)/2
A' = 3^p A
B' = 3^p B + pD
D' = 2D
```
Both lifts always exist because A is odd. This is the finite parity-vector correspondence of [Bernstein–Lagarias](https://websites.umich.edu/~lagarias/doc/bernstein.pdf), expressed as a one-chord lift. To follow a single starting integer, read the chosen lift from its next binary address bit. To process whole families, intersect the resulting singleton residue class with x≥2.

For D>A every survivor of that prefix (not below its start at this checkpoint) must satisfy x≤floor(B/(D−A)); for D≤A every legal start survives that checkpoint. Intersecting all such caps gives the exact starts still nonretreating, as a truncated dyadic arithmetic progression. Adding any fixed set of odd-modulus checks simply refines the progression by CRT. It cannot decide the next chord on an unbounded progression: adding the current dyadic stride times the odd checking modulus leaves all old observations unchanged and flips the next parity.

There is no loss from replacing the full framed word by the **exact** triple (A,D,B): if s>0, the least power of 2 in B identifies the first odd position i of the word. Subtract 3^(s−1)2^i and repeat. D determines all the remaining even positions. Thus storing the affine map exactly is not the same as forgetting its carry or projecting it to a handful of tables.

## Spheroid, cuboid, simplex: what each view can forget

* Spheroid: normalize the t signed chord bits to the unit sphere. Weights are latitudes relative to the all-ones axis. This is a precise way to group by odd count, but a latitude discards order.
* Cuboid: keep the independent address registers (r mod 2^t, x mod 19, x mod 27). They tile a rectangular product by CRT, but only the first axis selects a branch. The two old 18-beat unit clocks are faithful on their own coordinates.
* Simplex: normalize the nonnegative triple (A,D,B) by its sum. For fixed x, the edge of retreat is the line given by x(D−A)=B; strict retreat lies on the side x(D−A)>B. Check the prefix points, not just the last point. The unnormalized triple holds the integer carry; the marked triangle of chords holds chronology.

These two forgetful models fail even jointly: consider the chronological words 1^31 0^18 and 0^18 1^31. They have the same weight, length, and exact slope. Their additive numerators differ by (3^31−2^31)(2^18−1), so their terminal affine maps agree modulo both 19 and 27. Pick starts for each in any one common pair of residue classes on those odd tables. Every legal start on the first word avoids retreat throughout because the minimum slope on its nonempty prefixes is greater than one. Every legal start on the second retreats immediately. The same construction works over any fixed odd checking modulus M by taking the zero-block length a multiple of ord_M(2) and choosing enough ones.

The exact language of words admitting **arbitrarily large** unretreated starts is not regular. It is exactly the words with 3^(number of ones)≥2^(prefix length) at every prefix: a contracting prefix makes the surviving set finite, while an all-expanding prefix list leaves every legal start. After 1^a, the largest admissible appended zero-block length is floor(a log_2 3)−a. This has infinitely many distinct values, so infinitely many residual languages (distinguish with a zero block). Consequently a bounded set of autonomous board states reading one bit at a time cannot answer that query exactly. This does not rule out a growing board with integer registers, nor use of bounded boards preceded by an unbounded oracle.

## Sharp first-contraction envelope, and 51,937 shortcut steps

Now keep the timing, but choose the largest carry possible. Let s≥1 be the number of odd steps at the **first** prefix with slope below one, and write alpha=log_2(3). That prefix must end with an even step, so its length is K_s=floor(s alpha)+1, the binary bit length of 3^s. If i_j is the zero-based position of the j-th odd step, the preceding prefix has slope at least one and hence i_j≤floor((j−1)alpha). These upper limits are simultaneously attained: insert each odd step at its latest permitted position and finish with even steps up to K_s. Indeed, until the next odd step the prefix length never exceeds the floor for the current odd count. The carry is the sum of 3^(s−j)2^i_j, so the maximal carry is exactly the output of
```
A_0=1, Bmax_0=0
A_s = 3 A_(s−1)
Bmax_s = 3 Bmax_(s−1) + 2^(bit_length(A_(s−1))−1)
R_s = floor(Bmax_s / (2^bit_length(A_s) − A_s))
```
In particular, a failure to retreat at this first contraction must start at x≤R_s. For a partially fixed word, subtract each forced positional shortfall 3^(s−j)(2^floor((j−1)alpha)−2^i_j) from the envelope; this is a safe pruning rule before the remaining chords are known. For a fully fixed word combine the exact cap with its least legal address, not just its slope. At 27, s=37, K_s=59, exact B=1100931843921811423, and the cap is 8. The only legal positive congruence class is 27 mod 2^59, so the entire cylinder retreats at 59.

Exact integer computation for 1≤s≤32768 gives max R_s=206178386, attained at s=15601, K_s=24727. The companion replay checks the finite interval from 2 to that bound by tracking the exact slope boundary and the integer orbit. Combining those checks with the envelope proves: **for every integer x≥2, if its first contracting prefix occurs within 51,937 shortcuts, its first actual retreat is at that prefix**. Equivalently the proof covers first crossings with at most 32768 odd steps. For comparison, the smaller envelope for s≤4096 is 1086054, attained at s=3631. Uniformity here is in the *starting integer* given the time cap, not a finite list of starts. Scaling this approach needs information about close encounters of powers of 2 and 3 and about actual least addresses. No uniform time cap is possible, by the arbitrarily long all-odd starts x≡−1 mod 2^t.

The slope/stopping-time agreement itself is the [Terras conjecture discussed by Rozier–Terracol](https://arxiv.org/abs/2502.00948), not a new conjecture. This gives a finite-horizon uniform certificate, not a full proof, nor a priority claim on the numerical horizon. It also does not rule out paradoxical revisits above the starting value *after* first retreat.

The same lift works for prescribed signed odd steps by replacing each +p in the u and B updates by p epsilon, epsilon in {−1,+1}. The new feature is a *lower* cutoff: at an expanding prefix A>D, a negative carry requires x≥ceil(−B/(A−D)) to stay above its start. At a contracting prefix it still gives an upper cutoff. So arbitrary prescribed signed templates leave exactly one dyadic congruence class intersected with an interval (possibly empty), not a disconnected union. For fixed minus sign B≤0, every first slope contraction beats the start, but the negative carry can also make retreat happen *before* the first contraction. This is why the proof does not transfer by treating the two signs as interchangeable.

## What remains

A terminating certificate search must eventually cut every branch whose least positive address stabilizes at an integer x≥2. If a minimum address rises forever, that branch by itself is not a fixed positive integer counterexample; its finite prefixes keep requesting larger starting integers. Showing that every branch surviving indefinitely has this property would prove Collatz by descent, and is not known. The finite theorem removes all early contracting prefixes from that frontier, and the board obstruction says why another fixed residue lens or a spherical weight alone cannot finish the job. The next proof target in this formulation is a lower bound on the least legal address as a function of late first-contraction carries, together with a separate exclusion of a positive integer whose slope never drops below one.

## Replay (JavaScript, Node or any modern JS console)

The scan found zero exceptions, maximum first retreat time 376 at 63728127 (first maximizer encountered), and zero fast-path fallbacks. Even starts need no scan. All arithmetic in the Number loop is exact: it restarts with BigInt if y exceeds floor((2^53−2)/3), and the threshold table itself uses BigInt. The loop throws on any failure to retreat or to cross within its verification cap.

```js
let A=1n,B=0n,K=1,M=0n,arg=0,at=0;
for(let s=1;s<=32768;s++){
  B=3n*B+(1n<<BigInt(K-1));
  A*=3n; K=A.toString(2).length;
  const R=B/((1n<<BigInt(K))-A);
  if(R>M){M=R;arg=s;at=K;}
}
if(M!==206178386n || arg!==15601 || at!==24727 || K!==51937)
  throw Error("envelope mismatch");
const L=2048, minOdd=Array(L+1); let P=1n,j=0;
for(let t=0;t<=L;t++){
  while(P<(1n<<BigInt(t))){P*=3n;j++}
  minOdd[t]=j;
}
function slow(n){
  let y=BigInt(n),x=y,s=0;
  for(let t=1;t<=L;t++){
    if(y&1n){s++;y=(3n*y+1n)>>1n}else y>>=1n;
    if(s<minOdd[t]){
      if(y>=x)throw Error("failure at "+n);
      return t;
    }
  }
  throw Error("verification cap at "+n);
}
let max=1,record=2,fallback=0;
for(let n=3;n<=Number(M);n+=2){
  let y=n,s=0,t=0;
  for(;;){
    if(y>3002399751580330 || t===L){fallback++;t=slow(n);break;}
    t++;
    if(y%2===1){s++;y=(3*y+1)/2;}else y/=2;
    if(s<minOdd[t]){
      if(y>=n)throw Error("failure at "+n);
      break;
    }
  }
  if(t>max){max=t;record=n;}
}
console.log({M:String(M),arg,at,horizon:K,max,record,fallback});
```
