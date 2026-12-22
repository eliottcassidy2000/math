# First disconnected complementary carry basins despite all congruences

22 December 2026. Exact finite census and entropy certificate extending the finite packet and two-color SCC criteria (012f8c1dfe0493efb7ac9a0a1359d75ae5c4ea6e, 3ce3defaa10662d0bd2929e0cf16b7cc6cb5eb1d).

Normalize an integer multiplier m by removing powers of ten. In order to preserve both kinds of arbitrarily long runs of a nonconstant 6/7 tape, m must be 1 modulo 90: the finite packet forces units digit 1, and the 7-baseline forces m=1 mod9. For such m put C=(m-1)/9. Read the binary carry graph backward through the decimal tape (from the least significant digit): from carry c and input b in {0,1}, admit the edge to floor((c+mb)/10) if (c+mb) mod10 is 0 or1. Complement sends c to C-c, b to 1-b and output to its complement. Thus the zero carrier and all-one carrier have isomorphic SCCs. They need not be the SAME SCC even when a nontrivial zero return exists.

**Exact first counterexample:** m=90,818,191, C=10,090,910. The shortest nontrivial zero-return packet has 16 positions, including the padding at its high end, and underlying integers

    A=11011011
    B=1000000100101101
    m*A=B.

Therefore some irrational tapes preserve arbitrarily long six-runs. But the entire reachable set from zero has 54 states and excludes C, so *no tape* with arbitrarily long runs of both sixes and sevens can survive. Complement turns the zero SCC into a different SCC of equal entropy. This is a real complement-pair split rather than a scalar entropy difference.

Census by number of decimal digits of m, all normalized m>1, m=1 mod90, up to (but not including) 10^9:

| digits | nontrivial zero return | zero and C in same SCC |
|---|---:|---:|
|2|1|1|
|3|2|2|
|4|4|4|
|5|9|9|
|6|19|19|
|7|41|41|
|8|85|81|
|9|171|169|

There are exactly six disconnected cases in this entire scan. Shortest packet witnesses (trailing leading-padding zeros omitted):

|m|A|B|
|---:|---:|---:|
|90818191|11011011|1000000100101101|
|90819091|11011011|1000010010011001|
|90918091|11011011|1001100100100001|
|91818091|11011011|1011010010000001|
|900891901|11100111|10000000100101011|
|991890991|11100111|11010100100000001|

The four first exceptional multipliers share the same input packet, and the two next share another. This is a finite observation, not a claim of complete infinite classification.

## Entropy of the first split

For m=90818191 the zero SCC has 21 states and 25 edges. Suppress forced chains. Its four branch states A=0, B=10, C'=10000, D=1000000 have the following weighted edges (weight = original length):

    A -> A (1), D (9)
    B -> A (2), D (9)
    C' -> B (3), D (9)
    D -> C' (2), D (3).

The full recurrent language is irreducible and the binary labels determine a forward path from its starting carry. Eliminating the weighted transitions gives the equation

    (1-z)(1-z^3-z^11-z^14)-z^16=0.

Its first positive root z=0.823861878192... gives Perron radius 1/z=1.213795693756... and Hausdorff dimension -log10 z=0.084145592389.... The same holds for its complement SCC. Thus entropy alone cannot decide whether the two monochromatic phases can be reached on a single tape. The 16-step first return is also visible as the unique shortest nontrivial excursion A->D->C'->B->A.

## Exact reproducible census

```js
function test(m){
  const C=(m-1)/9, start=Math.floor(m/10);
  const queue=[start], visited=new Set(queue);
  let zero=false,top=false;
  for(let i=0;i<queue.length;i++){
    let c=queue[i];
    if(c===0)zero=true;
    if(c===C)top=true;
    for(let b=0;b<=1;b++){
      let t=c+b*m;
      if(t%10>1)continue;
      let d=Math.floor(t/10);
      if(!visited.has(d)){visited.add(d);queue.push(d)}
    }
  }
  return {zero,top,states:queue.length};
}
let exceptions=[];
const want=[[1,1],[2,2],[4,4],[9,9],[19,19],[41,41],[85,81],[171,169]];
for(let n=2;n<=9;n++){
  let low=10**(n-1),high=10**n,one=0,both=0;
  for(let m=Math.ceil((low-1)/90)*90+1;m<high;m+=90){
    let r=test(m);
    if(r.zero){one++;if(r.top)both++;else exceptions.push(m);}
  }
  if(one!==want[n-2][0]||both!==want[n-2][1])throw Error("count");
}
if(exceptions.join()!=="90818191,90819091,90918091,91818091,900891901,991890991")
  throw Error("exceptions");
```

All arithmetic is within 2*10^9 and exact in JavaScript Number; there is no search cutoff on reachable states. Starting at the first nontrivial edge rather than zero removes the trivial zero loop from the existence test. If zero is reached then this search has visited exactly the same set as starting at zero. Top reachability implies return by complement. To certify the displayed branch graph, trim the first reachable set to those that can reach zero, and follow each forced chain between outdegree-two vertices.

## History

* [March blue-pair transfer caveat](https://github.com/eliottcassidy2000/math/commit/78aa7564652165150bf7ff148aceba1647be1c23): complement-related structural data should not be identified just because a scalar statistic agrees. The earliest version's overstrong claim was corrected; here the exact graph conjugacy does give equal spectra, but not connectedness.
* [March dihedral mod-four reflection study](https://github.com/eliottcassidy2000/math/commit/835660e09143bb4acfbc1508ba3dc95e39dff002): reflection as an operation on two shores rather than a fixed point. The new carry example exhibits exactly a paired, non-self component.
* [Phase-marked equivariant composition extension](https://github.com/eliottcassidy2000/math/commit/904460cf22dd768d83c29c7cd94e7d2979edbff2): local compatible phase data need a joint extension to glue. The arithmetic congruence and separate finite packets are compatible but cannot be linked at the first split.

This is a finite exact onset of a dynamical obstruction, not an unbounded-run or digit theorem for pi.