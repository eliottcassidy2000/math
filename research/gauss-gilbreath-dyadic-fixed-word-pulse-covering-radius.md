# Exact dyadic pulse-budget lower bounds for fixed Gilbreath synchronizers

A fixed physical half-gap word over {1,2} must merge every pair of same-parity entrance edges of width n bounded by H. In the binary-feeder test keep the first n−1 positions shared, and compare final heights H and H−2. That pair needs H−1 actual unit pulses at its last position. [Neményi](https://github.com/eliottcassidy2000/math/blob/d42238e89109ff2b1edfe54ec48a8375d0f0ac18/research/gilbreath-fixed-two-gap-minimum-and-prime-alternation-barrier.md) uses the arbitrary first n−1 binary phases to prove max(n+H−2,2H−2) as a lower bound. The whole phase trace yields a sharper formula.

Let P be a power of two, and consider widths n=P or n=P+1, with n>=2. Among T successive time slots put c_r in residue lane r modulo P. The largest possible guaranteed pulse count over binary feeders equals
```
R(T)=sum_r floor(c_r/2) + epsilon,
```
where epsilon=1 precisely when n=P and every c_r is odd, and is zero otherwise. Therefore R(T)>=H−1 is necessary for a general fixed word. For example, width 8, cap 4 needs at least 11 appends, compared with the previous bound of 10. For cap 4 and width 4 the binary test first passes at seven, but the full integer optimum is **eight**.

## Proof

The all-possible feeder output traces form an affine translate of the kernel of the (n−1)-st binary difference, on T time slots. This holds whether the first physical gap is 1 or 2: in the second case use the explicit freely prescribable time-1 binary feeder of Neményi's proof, and include its last bit as the first output. The homogeneous traces are exactly the claimed kernel by the causal cumulative-XOR recurrence and its n−1 independent initial output bits. The kernel at order P is made of P-periodic traces. At order P−1 the phases are the P-periodic even weight words, since the first P−1 Pascal row consists of ones, and its homogeneous equation also implies order P. For T<P use restrictions of the infinite phase words; any unobserved lane has zero cost.

The minimum number of ones in an affine coset chooses each lane's bit or its complement; without the phase constraint the local minimum is min(k,c_r−k). Over input traces its largest total is sum floor(c_r/2). With the even-weight phase constraint, an even lane can be balanced to allow either correction at no extra cost. In general write d_r=|c_r−2k| and d0_r=c_r mod 2. The unconstrained lane minimum is sum floor(c_r/2) minus (sum_r (d_r−d0_r))/2. If a parity repair is needed, it costs min_r d_r. When there is an even lane and min d_r>0, all d_r>=1 and that even lane has d_r>=2. For P>=2 the penalty sum(d_r−d0_r)/2 is at least min d_r: for min d_r=1 use the even lane, and for min d_r>=2 use one even lane rounded up to even and another rounded up to its allowed parity if necessary. More explicitly, for odd min d_r=2a+1 the even lane costs at least a+1 and the other lane at least a; for even min d_r=2a the even lane costs a and the other lane costs at least a. When all lanes are odd, the same comparison permits an increase of at most one (min d_r=2a+1, penalty at least 2a). Balanced odd lanes with the preferred phase of wrong parity attain that extra one. Balanced lanes attain the base when any lane is even.

Every affine coset involved is attainable by some physical word. Start with half-gap 1. A kernel phase can prescribe the first bit, so choose a representative of the target coset with that bit matching the zero-entrance response. Later deepest new-only entries are binary, and the latest physical gap has parity coefficient 1, so {1,2} gives free control of each subsequent boundary bit. Its coefficient on the feeder's last bit in the cumulative-XOR update is also 1. Thus the target trace can be prescribed recursively, proving the exact binary optimum, not just an abstract coding bound.

## The first finite separation on a four-position cap-four board

At width four with H=4, exactly 16 of the 128 seven-letter words pass the binary-feeder test, and every one fails on some nonbinary feeder. For 1,2,1,1,1,1,1, the pair (4,3,1,0) vs (0,1,3,0) ends with old suffixes (0,0,0,1) vs (0,0,2,1). At eight letters there are 16 synchronizing words; one is 2,1,1,1,1,2,1,1. Direct replay:
```js
function step(a,h){const b=[h];for(const x of a)b.push(h=Math.abs(h-x));return b;}
function count(T){
 let ok=0,binary=0,both=0;
 for(let w=0;w<2**T;w++){
  let p=[],D=[];
  for(let t=0;t<T;t++){p=step(p,1+(w>>t&1));D.push(p.at(-1));}
  let goodB=true;
  for(let q=0;q<8;q++){
   let a=[q&1,q>>1&1,q>>2&1],s=0;
   for(let t=0;t<T;t++){if(t||D[0]===1)a=step(a,D[t]).slice(1);s+=a[2];}
   if(s<3){goodB=false;break;}
  }
  binary+=+goodB;
  const seen=new Map();let good=true;
  for(let z=0;z<625;z++){
   let a=Array.from({length:4},(_,j)=>Math.floor(z/5**j)%5);
   const key=a.map(x=>x&1).join("");
   for(const h of D)a=step(a,h).slice(1);
   const v=a.join("");
   if(seen.has(key)&&seen.get(key)!==v){good=false;break;}
   seen.set(key,v);
  }
  ok+=+good;both+=+(good&&goodB);
 }
 return [binary,ok,both];
}
if(count(7).join()!=="16,0,0"||count(8).slice(1).join()!=="16,16")throw Error("check");
```
This distinguishes optimizing the phase budget from optimizing the full integer control. Archive lenses: the subset-cube quotient motivates the even-weight seam, the Golay read analogy suggests pricing each lane before parity repair, and the multiscale Collatz offset analogy distinguishes a matching binary trace from a matching integer orbit. No statement about prime realizability is needed for this finite obstruction.
