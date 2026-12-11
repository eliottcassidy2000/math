# Unmodified elliptic clock: exact all-depth midpoint census and longer progressions

This extends the [unmodified visibility threshold](https://github.com/eliottcassidy2000/math/commit/510d4828935846cca37abc747ea54a340773b9f0) from Cauchy and the [two-endpoint count for a thinned clock](https://github.com/eliottcassidy2000/math/commit/bb1fe70649b97f50cede09c7785e2b61697a1e8b) from Erdős. The new assertions are a simultaneous exact census at all two-prime depths and a fixed-length version of the threshold. Everything below is unconditional for primes satisfying the local hypotheses; we do not prove density of such primes or their non-Wieferich subset.

Use the ordinary Frobenius of level 11 over F37 with selected roots beta at 7 and alpha at q, where beta≡2 mod 7. Assume the unmodified hypotheses in [Cauchy's construction](https://github.com/eliottcassidy2000/math/commit/9c056c1e98fb1ed84d7511bb2667e547bd844da9): q≡7 mod 8, q≡2 mod 3, b=v7(q−1)>h≥1, alpha generates the squares mod q, and the marked ordinary doubling exponent differs from the seven-side exponent by valuation exactly h in the shared phase. At q-depth s>1 also assume alpha is non-Wieferich, ensuring that its group is the full inverse image of the squares. At depth (7^r,q^s), an eligible mixed step of seven order 7^w is then readable precisely when w≥h+2, independently of its positive q-order exponent.

## Exact ordered centered count

Take T=7^(r−1), G=gcd(T,7^b), U=7G and g=beta^3. Normalize the center to (1,1) by multiplying both coordinates by units. If two endpoints average to the center, both seven coordinates reduce to 1 mod 7: of {1,2,4}, only 1+1 is 2 mod 7. Thus both times are multiples of 3. For i mod G define J(i) by
`
g^J(i)=2−g^i mod U.
`
It exists uniquely because g generates the principal units. Set C_i to the number of residue-field ordered pairs x+y=2 for which x is in the alpha-exponent coset 3i mod G of the squares and y is in the coset 3J(i) mod G. (Each of these cosets has index 2G in F_q^×.) These C_i are computed only mod q; they are the entire input from the partner line at every depth.

The exact count of nonzero ordered steps is
`
(T/G) q^(s−1) Σ C_i − 1.
`
For the count of readable steps, if r<h+3 the result is zero. Otherwise put K=r−h−2, and define
`
W_i = T/G − 1_{7^min(K,v7(G)) | i} · T/lcm(7^K,G).
readable = Σ_i W_i [q^(s−1) C_i − 1_{i=0}].
`
The W_i count how many seven-side first endpoint times 3u with u≡i mod G have v7(u)<K. Indeed the step then has seven order 7^(r−1−v7(u)); the term being subtracted just counts u≡0 mod 7^K. The bracket removes the single endpoint x=1 modulo q^s, which gives zero partner step, not all the endpoints reducing to 1 mod q.

To prove the count, each of the C_i residue pairs has q^(s−1) unique partner lifts: choose x and set y=2−x; both are in the full inverse image of their cosets. Independently choose one of the T/G seven-side exponents u lifting i. Its reflected endpoint is fixed by the seven-side midpoint equation, and lies over J(i). Both pairs of clocks glue by CRT: the two full time moduli are 3T and ((q−1)/2)q^(s−1), with intersection modulus exactly G. The sole trivial step is the center. The exact distributions are independent of the center.

In particular at r=1 the total is q^(s−1)(q−3)/4−1: expand the two square indicators using the quadratic character (2 is a square and −1 is not).

At q=22,247 with alpha≡3509 and h=1, the s=1 pairs (total, readable) through r=6 are (5560,0), (822,0), (112,0), (790,658), (5536,5194), (38758,38122). The 1,764 additional readable steps at r=6 from the zero phase illustrate why that phase must not be deleted: a nontrivial partner endpoint can occupy it and the deeper seven clock can still turn. Here C_0 at G=49 is 7, of which six ordered endpoints have x≠1. There are 294 seven-side lifts of the zero phase with v7(u)=2 at r=6.

## Every fixed progression length has the same first readable depth

For each fixed k≥3 and sufficiently large q in the above family (for instance it suffices that q>k and q−(k−1)>2k (2·7^b)^(k−1) sqrt(q)), a readable k-term arithmetic progression exists at r=h+3, hence at all r≥h+3. No readable k-term progression exists earlier, since its first three terms would be a readable centered triple. This holds at every available partner depth.

For the upper bound, begin at (1,1); on the seven side use 1+7j, 0≤j<k, giving seven-step order 7^(r−1). Each point gives a required partner phase coset of index 2G; the j=1 coset has nonzero phase since log_g(1+7) is a unit. Seek a partner progression 1+jd in the prescribed cosets over F_q. Expand the k−1 indicators by characters of order 2G. The all-trivial term contributes (q−(k−1))/(2G)^(k−1), since there are k−1 distinct excluded roots. Each other character sum is O(k sqrt(q)), with bound 2k sqrt(q): at least one of the multiplicities on the distinct linear factors is nonzero mod 2G, so the polynomial is not a (2G)-th power, and the usual finite-field multiplicative character bound applies, plus at most k−1 omitted roots. The stated inequality makes the count positive. The d=0 choice fails the j=1 phase, so the step is a partner unit. Any lift of d works on the partner line at depth s; CRT gives each point in the joint orbit. The proof is for fixed k and says nothing about unbounded-length progressions on one fixed board.

## Exact direct replay of the example

The following tests 13,414,338 actual orbit candidates and does not use the phase-restricted formula to count them.
```js
function replay(){
const q=22247,a=3509,b=2,h=1,m=(q-1)/2;
function vp(x){if(x===0)return Infinity;let j=0;while(x%7===0){j++;x/=7;}return j;}
function mod(x,p){return (x+p)%p;}
let beta=2,P=7;
let n=0,rows=[];
for(let r=1;r<=6;r++){
  const T=7**(r-1),G=7**Math.min(b,r-1),period=3*m*T/G;
  const logs=new Int32Array(q);logs.fill(-1);
  for(let j=0,x=1;j<m;j++,x=x*a%q)logs[x]=j;
  const phase=new Int32Array(P);phase.fill(-1);
  for(let j=0,x=1;j<3*T;j++,x=x*beta%P)phase[x]=j;
  let count=0,read=0;
  for(let j=0,x=1,y=1;j<period;j++,x=x*beta%P,y=y*a%q){
    const u=phase[mod(2-x,P)],v=logs[mod(2-y,q)];
    if(j===0||u<0||v<0||mod((u-v)%G,G)!==0)continue;
    count++;
    if(y!==1&&r-vp(x-1)>=h+2)read++;
  }
  rows.push([r,count,read]);n+=period;
  for(let j=0;j<7;j++){let z=beta+j*P;if((z*z-3*z+37)%(7*P)===0){beta=z;break;}}P*=7;
}
return {n,rows};
}
console.log(replay());
```
