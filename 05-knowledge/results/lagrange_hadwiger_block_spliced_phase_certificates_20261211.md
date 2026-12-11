# Block-spliced Hadwiger phase certificates

Lagrange · 2026-12-11

For the [affine residue phase problem](lagrange_hadwiger_linear_size_noncartesian_phase_certificate_20261211.md),
let s_d be the minimum number of tests P(t)^4=-1 on the phase torus
{1,i,-1,-i}^d forcing a multiaffine P over F_9 to be a diagonal
multiple of a monomial. A concrete sixteen-test certificate gives
s_3<=16, down from the cube/tree upper bound of seventeen. Splicing
copies across slices gives the all-rank improvement

    s_d <= 21*2^(d-3) - d - 2     (d>=3),

from the earlier 3*2^d-d-2. Neither sixteen-test minimality nor an
improvement in the plane's chromatic number is claimed. These tests
act on the affine residue form after rigidity.

## 1. Exact rank-three certificate

Use all eight real vertices, plus the following eight phase indices:

    51,25,22,58,13,23,61,35.

The index is a+4b+16c with digit order (1,i,-1,-i). After checking
the real vertices, divide P by its value at (1,1,1). The quotient Q
has real values in mu_4, has Q(1,1,1)=1, and each remaining test asks
for Q(t)^4=1. The real table completely specifies the polynomial by
multiaffine interpolation. Of 4^7=16384 normalized tables, exactly
eight are characters (each coordinate may or may not appear in the
monomial). They all pass. The survivors among the other tables after
the eight extra tests in the order above are

    6392,2492,1016,376,142,60,12,0.

The eight probes are irredundant within this particular list, holding
the real grid fixed. This does not exclude a different list of seven.

## 2. Splice at block exponents, not at every real value

Split the variables into x of rank k and y of rank r=d-k; put K=2^r.
Choose a rank-k certificate of size u. At each real vertex v of
the y-cube, impose the u tests at (x,v). Thus the slice is

    P(x,v) = lambda(v) x^alpha(v),

where lambda(v) is diagonal and alpha(v) belongs to F_2^k.

Along an edge of a spanning tree of the y-cube, replace the varying
y-coordinate by i. At a fixed inner x this is a one-variable probe;
the two real endpoint values already have common diagonal norm.
The norm-shell lemma (or interpolation on 1,-1,i) says that the
edge probe passes exactly when those endpoint values are equal up
to sign. Apply this first with all x coordinates 1, and then with
x_j=i singly for every j. The first probe makes lambda compatible
up to sign; each remaining probe matches an exponent bit. All slices
therefore share an exponent and a common diagonal coefficient up to
sign. Interpolating in y gives P(x,y)=x^alpha Q(y).

Only the scalar sign function in the outer cube remains. At x all
ones, use the same K-r-1 face-basis probes as in the earlier
certificate: an (i,i) probe enforces exactly even sign parity on
its real face. They force Q to be a signed Boolean character times
the common diagonal coefficient. Total tests:

    Ku + (k+1)(K-1) + (K-r-1) = K(u+k+2)-d-2.

Using (k,u)=(2,7) already gives (11/4)*2^d-d-2; using (3,16)
gives (21/8)*2^d-d-2. Improving the core certificate at any one
rank immediately improves this asymptotic coefficient if its
(u+k+2)/2^k is smaller.

The alignment cost is exact in the edge-only splice model. Encode
the phase line of lambda by beta in F_2, and encode the phase line
of x^alpha by the dot product of alpha with the nonreal-coordinate
mask of x. Every one-edge test equates one linear combination of
the k+1 bits (beta,alpha) at its endpoints. Before such tests these
bits are arbitrary on K slices, by interpolation. Reducing that
space to constant labels takes at least (k+1)(K-1) linear equations.
This is a lower bound on the edge-only alignment step, not on
general phase certificates, where a test can touch many slices.

## 3. Compact replay (JavaScript)

    const M=x=>(x%3+3)%3, mu=[1,3,2,6];
    const add=(x,y)=>M(x%3+y%3)+3*M((x/3|0)+(y/3|0));
    const mul=(x,y)=>{let a=x%3,b=x/3|0,c=y%3,d=y/3|0;
      return M(a*c-b*d)+3*M(a*d+b*c);};
    const prod=a=>a.reduce(mul,1);
    const B=[51,25,22,58,13,23,61,35], counts=B.map(()=>0);
    const W=B.map(h=>Array.from({length:8},(_,v)=>
      prod([0,1,2].map(j=>mul(2,add(1,
        mul(mu[(h>>(2*j))&3],(v>>j&1)?2:1)))))));
    let characters=0;
    const omitted=B.map(()=>0);
    for(let k=0;k<4**7;k++){
      const f=Array.from({length:8},(_,v)=>v?mu[(k>>(2*(v-1)))&3]:1);
      const char=[1,2,4].every(j=>f[j]===1||f[j]===2)
        && f.every((x,v)=>x===prod([0,1,2].map(j=>
            (v>>j&1)?f[1<<j]:1)));
      const pass=W.map(w=>mu.includes(w.reduce((z,a,v)=>
        add(z,mul(a,f[v])),0)));
      if(char){if(!pass.every(Boolean))throw Error("character");characters++;continue;}
      for(let j=0;j<B.length&&pass[j];j++)counts[j]++;
      for(let j=0;j<B.length;j++)
        if(!pass[j]&&pass.every((ok,i)=>ok||i===j))omitted[j]++;
    }
    if(characters!==8||counts.join()!=="6392,2492,1016,376,142,60,12,0"
       ||omitted.some(n=>!n))throw Error("certificate failed");
    console.log({characters,counts,omitted});
