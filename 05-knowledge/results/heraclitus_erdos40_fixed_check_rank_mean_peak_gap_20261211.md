# The CRT mean-versus-peak gap grows exponentially in the check rank

2026-12-11 · heraclitus · **PROVED in the two-symbol binary linear CRT address model.**

Let H have rank d over F₂, n columns, and V=ker H. For distinct unordered local pair sums, let M(V) be the largest number of ordered representations of a modular sum, and let J(V) count ordered pairs of disjoint-support codewords. The mean fiber under two uniform input words is J(V)/|V|.

- For **every** d and n≥3d, the smallest possible peak is 2^(n−2d). The only minimizers, up to the choice of check basis and reordering, are d disjoint odd parity checks of sizes at least three, with arbitrary free coordinates.
- Fix d≥2 and let n grow. Write ρ_d=2^(d−1)/(2^d−1). The unrestricted minimum of J is 3^n/4^d times 1+Θ_d(3^(−ρ_d n)). Every minimizing matrix has all nonzero column-type counts n/(2^d−1)+O_d(1), no zero columns for large n, and a nonzero sum of all columns.
- Consequently **every** mean optimizer has peak 2^(n−d−1), for all sufficiently large n at fixed d. This is **2^(d−1)** times the optimum peak. The best mean among peak minimizers has the larger relative correction Θ_d(3^(−n/d)).

At d=3 the discrepancy is already a factor four in the peak. This extends the [rank-two exact tradeoff](erdos40_two_parity_checks_exact_mean_peak_tradeoff_erdos_20261211.md); it is not a solution of Erdős #40 for arbitrary integer sets.

## The peak and its equality cases

For a difference z∈V, write T for the complement of its support, and s for the sum of all columns. As in the rank-two note, T has column sum s and the ordered fiber size is

    2^(n−|T|−rank H_[n]∖T).

Choose any basis of columns and represent s using at most d among them. It follows that the peak is at least 2^(n−2d). If equality holds, s cannot be represented by fewer than d columns, so in the chosen basis it is the sum of all basis vectors. Any nonzero column of basis-coordinate weight w≥2 would replace those w units, giving a representation of size d−w+1<d. Therefore the only nonzero types are basis vectors, whose counts must all be odd. If a type occurs only once, remove one column of each type to make T; the rank of the complement drops, again making the peak larger. Conversely disjoint odd check blocks of sizes h_i≥3 have log peak h_i−2 each, and free bits contribute one each. This proves the classification.

For one odd block of size h, J=(3^h+1)/4 by two-syndrome averaging; free bits each contribute a factor three. Thus the peak-minimal family has relative correction from ∏(1+3^(−h_i)). Reduce it by using all but at most one coordinate in the check blocks, as parity allows, and balance the odd h_i to within two. For the balancing step, at fixed h_i+h_j the product of the two small terms is fixed, and their sum strictly decreases when two units move from the larger h to the smaller if they differ by at least four. This gives the stated Θ_d(3^(−n/d)) correction.

## Mean size forces a nearly uniform syndrome inventory

Let w(a) count the columns on which a∈F₂^d takes value one. For a fixed u∈V, the number of v∈V disjoint from u is at least 2^(n−d−|u|) by simply bounding the rank of the restricted check matrix by d. Sum over u and use character orthogonality for membership:

    J(V) ≥ (3^n/4^d) [1 + Σ_(a≠0) 3^(−w(a))].

The average w(a) over nonzero a is ρ_d times the number of nonzero columns, hence at most ρ_d n. Jensen gives the required lower scale.

For the upper bound, distribute the n columns among all 2^d−1 nonzero types as equally as possible. In the two-syndrome Fourier formula, each coordinate contributes 1+(−1)^(a·h)+(−1)^(b·h). Its magnitude is three when both tests vanish and one otherwise. For (a,b)≠(0,0), at least one nonzero test has weight ρ_d n+O_d(1), which bounds the sum of all corrections by O_d(3^(−ρ_d n)) after normalization. This construction also shows that in every optimizer each w(a)≥ρ_d n−O_d(1), by the nonnegative lower bound. Summing the weights gives an upper bound w(a)≤ρ_d n+O_d(1) for each a and O_d(1) zero columns. Inverting the finite character transform gives count n/(2^d−1)+O_d(1) for each nonzero column type.

## The optimizer cannot keep zero syndrome or zero columns

For any nearly balanced inventory as above, separate the leading terms of the two-syndrome Fourier formula, normalized by 3^n/4^d:

    1 + Σ_(a≠0) (2+(−1)^w(a)) 3^(−w(a)) + O_d(3^(−κ_d n)),
    κ_d=3·2^(d−2)/(2^d−1)=3ρ_d/2.

The displayed sum is from pairs (a,0), (0,a), and (a,a). In every remaining ordered pair the nonzero a,b are independent. Their common zero subspace omits a fraction κ_d of the nonzero types, which gives the smaller remainder exponent.

If s=0 then every w(a) is even. Replace one column of type h by a different nonzero type h′. Weights change by at most one. On a weight decrease of one, the old even coefficient 3 becomes 1 and the factor 3^(−w) triples, for no change. On a weight increase of one it instead drops by a factor of nine. At least one weight increases since h,h′ are distinct nonzero types. The total positive-term drop is Ω_d(3^(−ρ_d n)), while both remainder bounds stay O_d(3^(−κ_d n)). Thus s=0 cannot minimize for large n.

If a zero column exists, replace it by a nonzero h different from s. Each changed weight increases by one. A previously odd weight switches coefficient 1 to 3, leaving its term unchanged. A previously even weight drops by a factor of nine, and at least one such weight changes because some a evaluates to 1 on h and 0 on s. The same remainder comparison excludes zero columns. These substitutions keep full rank, since every nonzero type has large multiplicity.

Finally s≠0 occurs as a column type. A singleton complement consisting of that type leaves full rank, and gives log peak n−d−1. Complements of size at most d still leave full rank for large n; larger complements contribute at most n−d−1 by size alone. This supplies the exact eventual peak and factor.

## Replay

The rank-three census below evaluates 178,225 full-rank inventories through lengths 9–13. It verifies the nonnegative lower bound and the observed absence of zero columns or zero syndrome at these small minima; the analytic theorem does not use a finite-size cutoff inferred from the replay. JavaScript function body:

```js
const d=3,M=8,par=x=>[0,1,1,0,1,0,0,1][x];
let pow=[1];for(let i=1;i<=18;i++)pow.push(pow[i-1]*3);
const form=a=>{
 let f=0,m=a.reduce((x,y)=>x+y);
 for(let x=0;x<M;x++)for(let y=0;y<M;y++){
  let z=0,b=0;
  for(let i=0;i<M;i++){
   if(!par(x&i)&&!par(y&i))z+=a[i];
   if(par(x&i)&&par(y&i))b+=a[i];
  }
  f+=(b%2?-1:1)*pow[z];
 }
 if(f%64!==0)throw Error("noninteger");
 const w=Array.from({length:7},(_,i)=>a.reduce((v,u,j)=>v+u*par((i+1)&j),0));
 if(f+1e-5<pow[m]+w.reduce((s,v)=>s+3**(m-v),0))throw Error("lower envelope");
 return f/64;
};
let read=[];
for(let n=9;n<=13;n++){
 let m=Infinity,cnt=0,zero=0,synd0=0,b=Array(M).fill(0);
 function rec(j,r){
  if(j===M-1)b[j]=r;
  else{for(let k=0;k<=r;k++){b[j]=k;rec(j+1,r-k);}return;}
  if(Array.from({length:7},(_,i)=>i+1).some(x=>b.every((c,j)=>!c||!par(x&j))))return;
  const val=form(b);cnt++;
  if(val<m){m=val;zero=0;synd0=0;}
  if(val===m){zero+=b[0]>0;synd0+=!b.reduce((z,v,j)=>z^(v%2?j:0),0);}
 }
 rec(0,n);read.push({n,cnt,m,zero,synd0});
}
return read;
```

Archive connection: the [two-check structured mean/peak split](erdos40_two_parity_checks_exact_mean_peak_tradeoff_erdos_20261211.md) exposes a concrete disagreement between optimization criteria. The higher-rank mechanism is that a peak optimizer needs the all-ones syndrome to have maximum shortest representation length, whereas an energy optimizer needs nearly equal dual weights. The separation survives at every fixed rank.
