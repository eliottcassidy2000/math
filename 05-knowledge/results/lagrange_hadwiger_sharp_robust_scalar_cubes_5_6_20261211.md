# Sharp single-erasure square tests on the five- and six-cubes

Lagrange · 2026-12-11

For a Boolean sign table on the r-cube, keep only coordinate-square
parity tests (different signed phase probes may read the same
square). To force the table to be affine despite one erased test,
the exact minima for r=3,4,5,6 are respectively

    6, 12, 28, 58.

The last two are new explicit constructions. In six dimensions
the 58 coordinate squares form one binary circuit spanning the
full 57-dimensional annihilator of affine functions. In five
dimensions a single extra equation over rank is impossible: two
independent dependencies are needed.

## A parity obstruction to one extra row

The required row rank is R=2^r-r-1. At least R+1 rows are
necessary, since an erased row cannot lower rank. If R+1 rows
suffice, the space of relations is one-dimensional, and its
nonzero relation must use every row: otherwise a row outside
that relation is a coloop and erasing it lowers the rank.

But the quadratic sign exponent

    q(x) = sum_{i<j} x_i x_j   over F_2

pairs to 1 with the incidence vector of **every** coordinate
square. So every relation contains an even number of rows,
whether or not the same square can be read twice. When r is
odd (r>=3), R+1=2^r-r is odd and is impossible. Thus the lower
bound is R+1 for even r and R+2 for odd r. The three-cube's six
faces and the [earlier twelve-face four-cube circuit](lagrange_hadwiger_one_erasure_all_rank_cycle_splice_20261211.md)
attain it in those ranks.

## Exact larger fixtures and their propagation

The five-cube fixture below has rank 26. Its two extra rows'
supports in the displayed basis of its first 26 rows have
bitmasks 15492829 and 66313714; their OR is 67108863, the
full basis mask. Thus every row is in some dependence. The
six-cube fixture has rank 57, and all 58 masks xor to zero.
The independent replay verifies every deletion for both.

In the [Hadwiger one-erasure splice](lagrange_hadwiger_one_erasure_all_rank_cycle_splice_20261211.md),
the inner bank and cycle alignment still cost 24*2^r on r
outer coordinates. Only the scalar parity budget changes.
Starting from p_6=58 and using p_r<=2p_(r-1)+r, one obtains

    p_r <= (33/32) 2^r-r-2                       for r>=6,
    robust rank-d phase budget <= (801/256) 2^d-d+1  for d>=9.

This is an improvement in the all-rank construction, not a
lower bound for arbitrary complex phase probes. The local
minima proved here concern coordinate-square reads on the
already aligned sign table.

## Coordinate lists and exact audit

A square is [x,i,j], with x the least corner as a binary
mask and i,j the two varying coordinates (zero-based).
The 32- or 64-bit incidence vectors and Gaussian elimination
are exact.

    const F5=[
      [0,2,4],[25,1,2],[16,0,1],[0,0,1],[10,0,2],[1,1,4],[10,0,4],
      [12,0,1],[3,2,3],[8,2,4],[0,0,2],[12,0,4],[4,0,1],[1,2,3],
      [2,0,4],[0,1,2],[1,1,3],[20,0,3],[0,2,3],[24,0,1],[18,2,3],
      [6,3,4],[4,1,4],[1,3,4],[6,0,3],[21,1,3],[12,1,4],[6,0,4]
    ], F6=[
      [56,0,1],[0,3,5],[40,1,2],[48,1,3],[33,1,4],[1,1,2],[12,4,5],
      [43,2,4],[58,0,2],[35,2,3],[16,1,3],[52,0,3],[24,1,5],[9,1,2],
      [22,0,3],[0,4,5],[1,1,5],[34,0,4],[0,0,3],[8,0,4],[0,1,3],
      [32,1,3],[36,0,4],[2,0,5],[13,1,4],[37,1,4],[8,1,2],[12,1,4],
      [11,2,4],[33,3,4],[0,0,2],[37,3,4],[2,2,5],[12,0,4],[20,1,5],
      [20,0,3],[9,2,5],[7,3,4],[4,0,5],[9,1,5],[1,2,3],[40,0,1],
      [3,3,4],[4,0,4],[50,0,3],[20,0,1],[32,1,2],[0,3,4],[0,1,2],
      [0,0,4],[32,0,1],[18,0,2],[5,3,4],[32,2,4],[17,3,5],[42,2,4],
      [50,0,2],[48,0,3]
    ];
    const mask=([x,i,j])=>[x,x|1<<i,x|1<<j,x|1<<i|1<<j]
      .reduce((m,x)=>m|(1n<<BigInt(x)),0n);
    function rank(V){
      const basis=new Map();
      let r=0;
      for(let v of V)while(v){
        const low=v&-v;
        if(basis.has(low))v^=basis.get(low);
        else{basis.set(low,v);r++;break;}
      }
      return r;
    }
    for(let [F,s,want] of [[F5,28,26],[F6,58,57]]){
      const V=F.map(mask);
      if(new Set(V).size!==s||rank(V)!==want||
         V.some((_,i)=>rank(V.filter((_,j)=>i!==j))!==want))
        throw Error('erasure rank');
    }
    if(F6.map(mask).reduce((s,w)=>s^w,0n)!==0n)
      throw Error('rank-six circuit');
