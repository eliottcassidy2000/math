# The whole original order-75 cap-75 box is empty

For p=5, e=2, depth three and raw order at least 75 in each of the
three original Lean local sectors, the **minimum equal original
slot cap is 76 over all total degrees**. This closes the cap-75
fence for higher tails as well as for the
[one-tail slice](https://github.com/eliottcassidy2000/math/blob/f8d91564da3caac0933da1e24071af04636d775c/research/heraclitus-witt-order75-single-tail-free-module-cap-floor.md).
It does not impose the other exponent cuts of the final certificate.

## Exact rank certificate

Use [the original two-slot local tests](https://github.com/Deicyde/alpoge-dec14/blob/97456339/Arithmetic/project-13/src/P/M01690.lean#L15-L37)
and [sector changes](https://github.com/Deicyde/alpoge-dec14/blob/97456339/Arithmetic/project-13/src/P/M34780.lean#L14-L42).
By the [one-sector normal form](https://github.com/eliottcassidy2000/absolute-shtuka/blob/8383e2be21273facf92cdd0b1a78efcfe56d2db1/sources/heraclitus-original-witt-depth-three-local-normal-form.md),
the first two tests leave the tensor of the named one-slot bases

    x0^a x1^b x2^c R^f,  b<10,
    a+5b+25c+50f <=75,   2a+5b+75f >=75,
    R=x0^25 x2−4 x1^10.

For each fixed total weight substitute the genuine length-three
Witt addition for the first slot and leave the other slot fixed.
Normalize the collapsing probe with the same relation
u1^10=4(u0^25 u2−R_U), and retain precisely the terms of raw
order below 75. These residual coefficients are independent tests
by the one-sector normal form. Integer ghost division constructs
the substitution *before* reduction to F5. In this case every
term with R_U already passes the test and is discarded.

I ran the published residual elimination on the cap-75 carrier in
two directions. The ascending pass verified degrees 114 through
140; the descending pass verified 150 through 135. Their overlap
checks the same ranks twice. At each degree the residual matrix is
injective. The opposing column counts, and therefore the ranks,
at degrees 114,...,150 are:

    2760,2956,3113,3270,3455,3594,3759,3884,4009,4160,
    4265,4398,4444,4490,4558,4580,4626,4584,4542,4518,
    4448,4398,4259,4120,3995,3824,3669,3424,3179,2944,
    2663,2394,2034,1674,1320,920,529.

There are 129,759 columns in this range. Degree <=113 is excluded
even without caps by [the first-weight argument](https://github.com/eliottcassidy2000/absolute-shtuka/blob/7ca205c320d5c81787f2e687fd0590282313eacb/sources/witt-order75-shear-degree113-excluded-first-degree114.md).
Degree >150 cannot occur in the cap-75 box. The degree-114 head
form (xy(x−y))^38 attains cap 76 using the sign convention of the
[explicit first basis](https://github.com/eliottcassidy2000/math/blob/f96f5ab55736d5b94110121fb5b7a06d364b5a29/research/weil-witt-order75-first-basis-and-sharp-slot-cap.md).
All changes preserve total Witt degree, so mixing degrees
cannot evade the exclusion.

## Reproduction

Use the exact JS rank kernel in the
[pinned cap-50 proof](https://github.com/eliottcassidy2000/absolute-shtuka/blob/0f289f1020067bc432434d728a0df0901ce31fff/sources/witt-depth-three-order75-three-sector-cap50.md#replay-nodejs).
Copy the code through the scan function (stop before its final
tests). Replace every literal 128 by 160, including in the
residual key, since head exponents can now reach 150. The
seven-digit integer keys remain exactly representable in JS
since 160^7<2^53. Then run:

~~~js
const expected=[2760,2956,3113,3270,3455,3594,3759,3884,4009,4160,
 4265,4398,4444,4490,4558,4580,4626,4584,4542,4518,
 4448,4398,4259,4120,3995,3824,3669,3424,3179,2944,
 2663,2394,2034,1674,1320,920,529];
for(let i=0;i<expected.length;i++){
 const n=114+i, a=scan(75,75,n,75,true,n);
 if(a.length!==1 || a[0].join()!==[n,expected[i],0].join())
  throw Error(JSON.stringify({n,a}));
}
console.log("37 exact full-rank blocks; 129759 columns");
~~~

This includes the earlier [cap-75 fence through 119](https://github.com/eliottcassidy2000/math/blob/ca414d3466d6f3fbea6971390df899b5fef42af7/research/witt-order75-cap75-fence-and-triangle-symmetry.md),
the [weight-120 check](https://github.com/eliottcassidy2000/abstract-structures/blob/45979cb1696c90867eec4469837d0f7bb13868fa/abstract-concepts/witt-order75-cap75-single-tail-exclusion-all-weights.md),
and extends the [cap-70 result](https://github.com/eliottcassidy2000/absolute-shtuka/blob/f5b404f496286496cc8da66cc86e3b0245b654af/sources/hardy-witt-order75-entire-cap70-exclusion.md)
to the exact minimum. This is a single explicit local-test
parameter, not a reconstruction of the full certificate.
