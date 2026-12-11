# Every finite surviving Rule 30 damage front synchronizes

The three- and five-bit front laws admit an all-width version.
Condition on extremal survival as in [Hadamard's damage transfer](hadamard_rule30_ambiguity_three_bit_damage_front_20261211.md).
For every \(k\ge1\), retain the \(k\) downstream bits in each
copy and drive them with the same fair stream, complemented in
the second copy. The pair chain has a unique closed irreducible
class and mixes uniformly from any initial pair state; more
precisely its TV error at time \(T\) is at most
\(C\exp(-c T2^{-k/2})\), with absolute constants \(c,C>0\).
There is also a deterministic word of length \(O(2^{k/2})\)
sending **every** initial pair state to one and the same state.
No positive-density assertion about growing fronts is needed.

Use strip columns numbered with 0 the permanent zero boundary,
1 the free extreme driver, and the first downstream bit at 2.
For any fixed starting state, the time word of column \(2j+1\)
after its \(j\)-step startup is iid fair: its leftmost driver
at time \(t-j\) occurs once along the unique maximum-speed
path, with coefficient one, and every other driver used is
earlier. This triangular argument works for the complemented
driver too. Thus a zero stretch at an odd column has a
geometric tail after startup.

At an even column \(2j\), a zero stretch forces the penultimate
odd column \(2j-1\) to avoid \(10^{j-1}\) on that time window,
by the [short backward pulse](hadamard_rule30_shield_full_poisson_forbidden_time_pulse_20261211.md).
After \(j-1\) startup ticks that penultimate word is fair even
conditional on the initial strip state, by the same driver
pivot argument. In chunks of \(O(2^j)\) independent time bits,
an unbordered pulse of length \(j\) occurs with an absolute
positive probability (second moment, using all starts).
Hence for a column of index \(i\), the expected time to see a
1 from any state is \(O(2^{i/2})\). This also holds uniformly
when restarting at any stopping time of the common driver.

Now couple two pair chains with the same future driver.
Once both copies agree between the two chains through
downstream width \(i-1\), they continue agreeing there.
In each copy the remaining bit at width \(i\) loses its
dependence on its own initial value on the next step when
its predecessor (column \(i\)) is 1: the OR gate then ignores
the bit being reset. Wait for a hit in each of the two copies,
sequentially if needed. The uniform hitting estimate gives
expected extra time \(O(2^{i/2})\). Summing over \(i\le k\)
gives \(O(2^{k/2})\); Markov's inequality and repeated fresh
blocks give the claimed exponential tail. The same induction
constructs a reset word: after a universally resetting prefix
for width \(i-1\), its lower pair state is fixed independently
of the old top bits. Select any continuation in which both
predecessors hit within \(O(2^{i/2})\), which exists by the
expectation bound. It resets the next width universally.
The reset word implies uniqueness of the closed class.

## Exact next front: six bits

With five downstream bits, the word 0100100 sends all 1024
pair states to 117 when states are encoded \(32x+y\).
The recurrent class has 28 states and gives exactly
\[
\begin{array}{c|ccccc}
\text{six-bit discrepancy} &101000&101001&101100&101101&101110\\
\text{probability} &1/9&2/9&1/9&2/9&1/3.
\end{array}
\]
This is for \(w\to\infty\) under extremal survival.
The following certifies the reset and stationary measure
with integer arithmetic; leading 1 is the extreme bit,
and the downstream bits are read from low to high.

~~~js
const U=(x,a)=>(((x<<2)|(a<<1))^((x<<1)|a|x))&31;
const step=(s,a)=>(U(s>>5,a)<<5)|U(s&31,1-a);
for(let s=0;s<1024;s++){
  let t=s;for(const a of "0100100")t=step(t,+a);
  if(t!==117)throw Error("reset");
}
const states=[39,55,101,117,163,179,225,241,299,315,361,377,
 551,567,575,613,629,637,675,691,737,753,811,827,873,889,947,1009];
const weights=[4,8,4,8,4,2,4,2,8,10,8,10,2,1,15,2,1,15,8,1,8,1,10,2,10,2,15,15];
const idx=new Map(states.map((s,i)=>[s,i])),r=weights.map(()=>0),counts={};
for(let i=0;i<states.length;i++){
  const s=states[i];
  for(const a of [0,1]){const t=idx.get(step(s,a));
    if(t===undefined)throw Error("not closed");r[t]+=weights[i];}
  let b=(s>>5)^(s&31),key="1";
  for(let j=0;j<5;j++)key+=(b>>j)&1;
  counts[key]=(counts[key]??0)+weights[i];
}
if(r.some((x,i)=>x!==2*weights[i])||weights.reduce((s,x)=>s+x)!==180)
  throw Error("balance");
console.log(counts);
~~~

## Growing front marks on the rare Poisson scale

The mixing bound also permits growing exact front shapes.
For \(k=k(w)\) with \(2^{k/2}=o(w)\), the conditional front
law, in TV on the entire \(k+1\)-bit shape, approaches the
stationary width-\(k\) law. In particular this holds throughout
\(k\le(2-\varepsilon)\log_2 w\) for any fixed \(\varepsilon>0\).
The ambiguity lifetime beyond \(w\) is independent of that
shape at one site: its new leftmost pivots are outside the
width-\(w\) gate prefix and outside the right inputs used by
the shape. It need not be independent of the within-depth
driver payload.

At bounded rare-event intensity the location process can be
marked by both the stationary growing shape and that geometric
lifetime with TV error
\[
 O_\lambda\left(w^{-1}+k2^{-w}
                  +\exp(-c w2^{-k/2})\right).
\]
Indeed carry the actual finite-depth shape through the
[local-dependence halo estimate](kaczynski_rule30_poisson_payload_macro_halo_threshold_20261211.md)
as a deterministic function of the known gate word and its
\(k\) right bits; if retaining growing lifetime, truncate as
in that proof. The number of possible marks is immaterial
when summing pair costs. Then replace each one-site mark law
by its stationary version using the coupling bound, at total
cost at most the expected number of marks times its TV error.
This limit is still for fair input and extremal survival.
