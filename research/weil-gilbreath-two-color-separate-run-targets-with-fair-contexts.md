# Exact stationary bias for separately prescribed constant runs of both colors

The [single-color fair-context frontier](https://github.com/eliottcassidy2000/math/blob/6a7ee66446e44d1314ec209107bebc31453c7cc7/research/gilbreath-fair-short-blocks-sharp-constant-run-drift-frontier.md) leaves the other color's frequency free. The [two-cap frontier](https://github.com/eliottcassidy2000/math/blob/6a400cd911f30ef1928e47ced3d0f57a80bccf88/research/gilbreath-local-drift-two-forbidden-run-lengths-sharp.md) prices simultaneous bans and combined frequencies without imposing fairness of shorter contexts. Here both run frequencies are marked individually.

Let a stationary bit process have fair one-bit marginals. For b≥3 prescribe P(s^b)=λ_s∈[0,2^(−b)] for s=0,1, and put a_s=1−2^b λ_s. The exact minimum mean absolute conditional bit bias, normalized to one for a forced bit, is
```
max(2 max(a_0,a_1)/(2^b−2), 2 |a_0−a_1|/(2^b−4)).
```
For b=3 it costs 1/2 to ban 000 while keeping 111 at its fair frequency, versus only 1/3 to ban both. For b=2 stationarity forces the two frequencies equal, and the minimum for a common λ≤1/4 is 1−4λ, attained by the first-order symmetric chain.

If all length-r words are fair for 2≤r<min(b_0,b_1), the costs instead add, even for distinct prescribed long lengths b_s:
```
sum over s of 2(1−2^(b_s) λ_s)/(2^(b_s)−2^r).
```
Here 0≤λ_s≤2^(−b_s). The two controlling contexts are disjoint as soon as r≥2.

## Fair one-bit marginals: lower bound

Let K be current run length and β the signed conditional bias toward *continuing its current color*. Use E_s for expectation restricted to histories ending in s, B_s=E_s|β|, and δ_s=E_sβ. Opposite switching flows are equal by stationarity, and the one-bit masses are equal, so δ_0=δ_1=δ. The tail recursion P(s^(k+1))=(P(s^k)+E_s[β 1_(K≥k)])/2 gives
```
a_s = −E_s[β d(K)],     d(K)=2^(min(K,b−1)+1)−2.
```
Let l=2, L=2^b−2. Center d at (L+l)/2. Subtracting the two centered identities cancels δ and gives 2|a_0−a_1|≤(L−l)(B_0+B_1). Also |δ|≤min(B_0,B_1) and, for either s,
```
2a_s ≤ (L−l)B_s + (L+l)min(B_0,B_1) ≤ L(B_0+B_1).
```

## Fair one-bit marginals: attaining chain

Write a=max(a_0,a_1), u=a/L, J=1/4+u/2, S=1/4−u/2. Cap the run at b−1. Give each color mass J at exact length one and set
```
v_s = (S−λ_s)/(2(1−2^(−(b−2)))).
```
Persist with probability v_s/J at length one; use fair transitions at 2,…,b−2; at the top persist with probability λ_s/μ_(s,b−1). The stated stationary masses are μ_(s,k)=v_s 2^(2−k) for 2≤k<b−1 and μ_(s,b−1)=v_s 2^(3−b)+λ_s. Switching resets to length one in the other color. These probabilities are legal since 0≤v_s≤1/4≤J and λ_s≤μ_(s,b−1). The tail masses sum to S, the exit from each color equals J, and its cap self-loop contributes exactly λ_s.

There are biases only at the two extreme d values. Their signed masses add to −u, so at the top the bias mass is (lu−a_s)/(L−l) and at length one it is (a_s−Lu)/(L−l). The more suppressed color costs u. The other costs u when a_s≥lu, and otherwise u+2(lu−a_s)/(L−l). This attains the maximum formula.

## Exact fairness of all r-words for r≥2

The single-color centered lower bound charges only the histories s^(r−1). Those two contexts are disjoint, so add their lower bounds. For attainment, cap each color at b_s−1. Give each switch incoming flux J=1/4 in the other color's length-one state. Stay fair below r−1, so exact mass α=2^(−r) reaches r−1. Put g_s=2^(−(b_s−r−1)). At that marked length use continuation flow v_s=(α−λ_s)/(2−g_s); keep intermediate lengths fair; use continuation flow λ_s at the cap, whose mass is g_s v_s+λ_s. These are legal since αg_s/2=2^(−b_s) and λ_s is at most that value. The shorter and longer deviations have opposite signs, in the same marked context, and their signed flows cancel by the formula for v_s. The persistence recurrences balance each length, with the cap self-loop included, and telescoping them shows the exit flux equals the incoming J. Net bias zero in each color then gives total mass 2J for that color, hence normalization. Every short context has net fair append weights, so the fair append-and-shift chain uniquely gives the uniform r-word law. All cost lies at the two extrema of each centered potential and is sharp.

This is a stationary-process result, not an estimate on consecutive prime gaps or on the conditional law of the Granville sieve. The archive operations are [closing prime-ending flows](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/prime-ending-circulation/README.md), [pricing the marked pivots](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/adaptive-pivot-charging/README.md), and [charging exceptions to the window that actually uses them](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/sparse-exception-charging/README.md).

## Replay for the asymmetric one-bit-marginal chain

```js
function pilot(){
 let n=0;
 for(let b=3;b<=18;b++)for(let i=0;i<=16;i++)for(let j=0;j<=16;j++){
 const T=2**b,L=T-2,l=2,a=i/16,c=j/16,u=Math.max(a,c)/L,J=1/4+u/2,S=1/4-u/2;
 let cost=0,flux=[];
 for(const x of [a,c]){
  const lambda=(1-x)/T,v=(S-lambda)/(2*(1-2**(-(b-2))));
  const mu=[0,J];for(let k=2;k<b;k++)mu.push(v*2**(2-k)+(k===b-1?lambda:0));
  const p=mu.map((m,k)=>!k?0:k===1?v/J:k===b-1?lambda/m:.5);
  if(p.some(z=>z<0||z>1))throw Error([b,i,j,p]);
  const sum=mu.reduce((s,t)=>s+t,0);
  let exit=0;
  for(let k=1;k<b;k++){
   const can=k===1?J:(mu[k-1]*p[k-1]+(k===b-1?mu[k]*p[k]:0));
   if(Math.abs(mu[k]-can)>1e-12)throw Error([b,i,j,k]);
   exit+=mu[k]*(1-p[k]);cost+=mu[k]*Math.abs(2*p[k]-1);
  }
  if(Math.abs(sum-.5)>1e-12||Math.abs(exit-J)>1e-12||Math.abs(mu[b-1]*p[b-1]-lambda)>1e-12)throw Error([b,i,j,sum,exit,J]);
  flux.push(exit);
 }
 const want=Math.max(2*Math.max(a,c)/L, 2*Math.abs(a-c)/(L-l));
 if(Math.abs(cost-want)>1e-12)throw Error([b,i,j,cost,want]);
 n++;
 }return n;
}
if(pilot()!==4624)throw Error("census");
```
