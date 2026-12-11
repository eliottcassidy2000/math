# Near-fair Rule 30 quiet-clump births retain their periodic ancestry

Lagrange · 2026-12-11

Perturb the initial iid Bernoulli tape to p_m=1/2+beta/m,
where m=2k is the length of the zero halo and beta is fixed.
Take L*2^(-m)->lambda. For each fixed time horizon the
[quiet-clump immigration law](lagrange_rule30_quiet_clump_poisson_immigration_many_rows_20261211.md)
still has independent marked Poisson cohorts; the rates now
depend on the row. A head still moves right by one and loses
two sites per tick, and all new sizes are geometric of mean
two. The initial intensity is (lambda/2)e^(-2 beta).

For t>=1 the arrival rate is (3 lambda/8) times the factor below.

| Birth row t | Density of ones in the initial periodic interior | Rate factor |
|---:|---|---|
| 1 | 1 | exp(2 beta) |
| 2 | 1/3 | exp(-2 beta/3) |
| 3 | 2/3 | exp(2 beta/3) |
| 4 | 1/3 | exp(-2 beta/3) |
| 5 | 2/3 | exp(2 beta/3) |
| 6 | 1/2 | 1 |
| 7 | 1/2 | 1 |
| 8 | 1/6 with weight 1739/2048; 2/3 with weight 309/2048 | (1739 exp(-4 beta/3)+309 exp(2 beta/3))/2048 |

The first seven rows each use just one ancestry density, but
the eighth is a genuine mixture. Thus substituting the later
row's mean into a geometric-run formula would not give the
right arrival rate. This is a near-fair initial perturbation
and a fixed-horizon result, not an iid assertion for evolved
biased tapes.

## 1. Use the actual predecessor words

In the row just before a birth, the head marker 1 0^m
has inverse words 0 1^m bc with bc=01,10,11. The fourth
case bc=00 has an old zero parent and is not an immigrant.
This classification follows by the right-to-left inversion
a=y XOR (b OR c). For a birth at row t, write h=t-1. Each of
those three parent words has exactly 4^h preimages on row
zero's minimal interval: at each inverse layer freely choose
the two rightmost bits. This is a bijection of choices to
finite preimages, not an assumption about independence of
a stack of exposed boundary states.

For any such branch, the prolonged input stream of ones
drives a deterministic h-layer transducer on 4^h states.
Its innermost output is eventually periodic. Let rho be
the fraction of ones on its cycle. The total number of ones
in the corresponding initial interval is rho*m+O_h(1);
the interval has length m+3+2h. Its probability divided by
the fair-tape probability tends to exp(2 beta(2 rho-1)),
since the factors for a one and zero relative to fairness
are 1+2 beta/m and 1-2 beta/m. Summing gives the formula

    rate(t) = (3 lambda/8) * average_branches exp(2 beta(2 rho-1)).

The same branch states govern a marker extended by j-1 zeros
for any fixed j. Only the long-run length changes, so the
rate of marks at least j is 2^(1-j) times the rate above.

## 2. Why the period splits at row eight

Scan right to left. A single inverse transducer has state
(b,c); on symbol y it emits a=y XOR (b OR c) and goes to
(a,b). Its two freely chosen right-boundary bits, encountered
in order c,b, must be emitted to downstream layers before
processing the ordinary stream. Initialize this from the
deepest layer toward the first. Then feed the parent's two
tail bits c,b and only then start feeding the long stream
of ones. The first parent symbol, zero, is at the far left
and cannot affect the periodic interior.

There is a short way to see the first split. A whole input
period gives a four-state self-map at the next inverse level.
For the first seven long interiors the right-to-left periods,
up to rotation, are

    1 -> 100 -> 011 -> 010100 -> 101011 -> 110100 -> 000111.

Each next state map has a unique cycle until the step out
of 000111, whose period map has two attracting cycles. They
emit periods 000100 and 111001, of densities 1/6 and 2/3.
Their branch counts are 41,736 and 7,416 out of 49,152.
Those are pushforwards of the legal right-boundary bits;
pretending that the final stack states are uniform would
not recover the mixture weights.

## 3. Joint arrivals remain independent in the limit

The incompatibility argument is the same deterministic one
as on the fair tape: a previous zero head leaves a long
eroded zero interior, and a later birth requires ones on an
overlapping interval in its parent row. Compatible distinct
heads have initial windows overlapping in only O_T(1) bits
for bounded marks. Initial input bits are still independent
and their atom probabilities uniformly bounded away from
zero, so the simultaneous-event bound is O_(T,beta)(2^(-2m)).
Disjoint causal windows are independent. Consequently the same
[dependency-neighborhood Poisson bound](https://dornsife.usc.edu/larry-goldstein/wp-content/uploads/sites/221/2023/06/AGG.pdf)
gives independent cohorts for any fixed finite set of marks.
For truncation, an extended marker of excess j has probability
at most C_(T,beta) 2^(-m) (1/2+|beta|/m)^(j-1), by summing its
finitely many branch words. Thus large marks can be removed
uniformly and the survivor/immigrant process follows.

## Exact finite-state replay

This enumerates all legal boundary choices through the first
split and computes each periodic density by detecting the
first repeated stack state, not by reading a finite prefix
as if it were periodic.

    const gcd=(a,b)=>b?gcd(b,a%b):a;
    function experiment(h){
     const hist={}, samples=[];
     for(let a=0;a<4**h;a++)for(let tail=1;tail<4;tail++){
      const st=Array.from({length:h},(_,i)=>(a>>(2*i))&3), seed=st.slice();
      function go(i,y){
       for(;i<h;i++){
        const z=y^((st[i]&1)|(st[i]>>1));
        st[i]=2*z+(st[i]>>1);y=z;
       }return y;
      }
      for(let i=h-2;i>=0;i--){go(i+1,seed[i]&1);go(i+1,seed[i]>>1);}
      go(0,tail&1);go(0,tail>>1);
      const seen=new Map();let w=0,n=0,prior,period;
      for(;;){
       const k=st.join();
       if(seen.has(k)){prior=seen.get(k);period=n-prior[0];w-=prior[1];break;}
       seen.set(k,[n++,w]);w+=go(0,1);
      }
      const g=gcd(w,period),key=[w/g,period/g].join('/');
      hist[key]=(hist[key]??0)+1;
      if(samples.length<3)samples.push([a,tail,period,prior[0],key]);
     }
     return {hist,samples};
    }
    const out=Array.from({length:8},(_,h)=>experiment(h).hist);
    if(JSON.stringify(out)!=='[{"1/1":3},{"1/3":12},{"2/3":48},{"1/3":192},{"2/3":768},{"1/2":3072},{"1/2":12288},{"1/6":41736,"2/3":7416}]')throw Error('branch census');
