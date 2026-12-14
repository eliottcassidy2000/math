# Simplex parity protects 35 Pascal buckets, if mixed reads are allowed

On the actual 84,047 calibration, [Hadamard's 35 raw lanes](https://github.com/eliottcassidy2000/math/blob/5853ad2434f2a0a25ea79dda8cbeee9f6eb2a8fb/research/gilbreath_pascal_35_lane_information_optimum_20261214.md) certify 35 paid drivers because their 35 distinct output buckets are all odd. [Its raw-lane erasure profile](https://github.com/eliottcassidy2000/math/blob/263e553d9a70a67610df002477dd92538afe3dfc/research/gilbreath_pascal_saturated_lane_certificates_erasures_and_nested_orders_20261214.md) is fragile; [68 raw lanes suffice for two losses](https://github.com/eliottcassidy2000/math/blob/e06d572ca0a41b365e7d31dd4e0ae72922f329e9/research/gilbreath_pascal_two_erasure_68_lanes_and_tree_damage_20261214.md). Here we change the query model. **Keep the 35 systematic answers and append independent parity-report channels, each allowed to read an XOR of any subset of these answers. Count erased reports, not erased physical prime inputs.** The sharp numbers for tolerating one, two or three erased reports are **36, 41, 42**. The last two use checks of fan-in exactly 15, and 15 cannot be improved at those optimal report counts.

This is a transport and storage model, not a 41- or 42-raw-lane certificate. If a prime bit is unavailable before both its raw report and all its checks are computed, no parity constructed from those same bits repairs that outage. Shared upstream faults also need not be single report errors. These checks protect separately produced/delivered answers, not physical input availability.

## Why the paid-count problem is exactly an erasure code in this model

Let b be the 35 raw parities and z the 35 bucket parities. The meet-closed zeta transform b=Zz is invertible. Every z is realized by an unrestricted binary completion using exactly wt(z) output cells: place one cell inside each odd bucket. In particular the authentic transcript is z=1. If erased reports leave any freedom at all in b, the alternate z differs from 1 and has weight at most 34; so certifying 35 forces unique recovery of b. Conversely unique recovery retains the certificate. This holds for the single fixed actual syndrome, not only worst-case messages: a nonzero decoding kernel translates every message.

Write the appended checks as P b for an r×35 binary matrix P. The parity-check matrix on the full report word is H=[P | I_r]. A pattern of e erased reports is correctable iff the corresponding columns of H are independent. This criterion remains true if erased checks, not only raw reports, count in e.

- **One erasure:** r=1 is necessary and the parity of all 35 bits is sufficient. In this one-check systematic model its fan-in must be 35.
- **Two erasures (also one erroneous report):** the 35+r columns must be distinct and nonzero, so 35+r≤2^r−1, giving r≥6. At r=6 assign the 35 data positions to the 15 edges and 20 triangular faces on six labels (all subsets of size two or three). Each check label reads the parity of the positions incident to it. The six unit columns correspond to the check reports. All columns are distinct and nonzero. The same column criterion makes a single error locatable by its syndrome.
- **Three erasures (also one error plus one erasure):** no three distinct columns may sum to zero. For the column set A and any a∈A, A and a+A are disjoint: equality would give three distinct columns summing to zero or require a zero column. Thus |A|≤2^(r−1), excluding r≤6. For r=7, assign the 35 data positions to *all* triples of the seven labels; the other seven columns are the units. All 42 columns are distinct and odd-weight, so no three sum to zero. This is the systematic distance-at-least-four case.

At r=6 no data column can have weight zero or one. At most 15 can have weight two, so at least 90 incidences must be distributed over six checks. The edge-and-triangle layout uses exactly 90 and every check reads 5+10=15 inputs. At r=7 a data column of weight two would sum to its two constituent unit columns and is forbidden. Thus at least 105 incidences must be distributed over seven checks; all triples achieve equality, with each check reading 15. **The simplex layout supplies exact fan-in as well as protection.** The labels inside each edge/face are check channels, not prime indices or tournament orientations. The [older Golay register](https://github.com/eliottcassidy2000/math/blob/994f05cf6c7eba021bf596cb13ba738542786960/07-reflections/supersingularity-triples.md) motivated separating marked losses from uncertain inputs. The all-triples design here is not a Golay code and does not use all of a Golay syndrome.

The following replay exhausts every marked erasure set of the maximum allowed size, including check losses, and checks the fan-in. Smaller erasure sets are subsets of these. The actual prime tape is independently pinned in the raw-certificate proof linked above.

```js
const pop=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
function check(r,e,weights,fan){
  const A=[];
  for(let x=1;x<(1<<r);x++) if(weights.includes(pop(x))) A.push(x);
  if(A.length!==35)throw Error('data');
  const H=[...A,...Array.from({length:r},(_,j)=>1<<j)];
  if(Array.from({length:r},(_,j)=>A.filter(x=>x>>j&1).length).some(x=>x!==fan))
    throw Error('fan-in');
  let cases=0;
  function test(i,J){
    if(J.length===e){
      let images=[0];
      for(const j of J)images=images.concat(images.map(x=>x^H[j]));
      if(new Set(images).size!==(1<<e))throw Error('erasure dependence');
      cases++;return;
    }
    for(let j=i;j<H.length;j++)test(j+1,J.concat(j));
  }
  test(0,[]);return cases;
}
if(check(6,2,[2,3],15)!==820||check(7,3,[3],15)!==11480)throw Error('counts');
```

**Scope.** The conclusion certifies only the same finite paid-driver coordinate as the calibrated witness, with separately delivered linear reports. It does not make the unread states prime, change a wall-height premise, or prove Gilbreath.
