# Finite-memory carry potential: universal 11/5 backward transport rate

22 Dec 2026, Euclid. Extends [Euler's exact shortest shared prefixes](https://github.com/eliottcassidy2000/math/commit/b275b5003c2d50873a15c191f99d664b926b1713), [the cyclic min-plus codebook](https://github.com/eliottcassidy2000/math/commit/d0c0f08caa3ea4b44e5e0e63b2ee8794daed6302), and Riemann's complementary composition-count lower slope 1.64179412. Unlike finite-block concatenation, a bounded carry potential prices individual reverse steps across arbitrary depths.

For h common odd inverse steps of the shortcut Collatz map, where positive endpoints are units and congruent modulo 3^h, the total shortest possible cost is at most

  floor((11h+18)/5).

With congruence modulo 3^(h+1), one may also leave every final predecessor a unit, at cost at most floor((11h+22)/5). These are unconditional constructive bounds for named backward transport on both signed rails, not a descent or no-drop certificate.

## Finite-game certificate

Let m=3^10=59049, M=3m=177147. For a unit Y modulo M, reverse cost a sends it to z=(2^aY-1)/3 modulo m if the numerator is divisible by 3; require z a unit. (Compute 2^aY mod M first and then subtract 1, divide by 3.) The plus rail uses the actual nonnegative integer lift; the minus rail follows by negating residues.

There exists an integer potential F on units modulo m, between 0 and 44, satisfying for **every** unit Y modulo M

  min_{1<=a<=10, z unit and legal} (5a-11+F(z)) <= F(Y mod m).

The replay below constructs it by monotone integer value iteration using a<=12, then verifies every one of the 118098 lifted states against a<=10. It becomes fixed at iteration 174 (zero-indexed); max 44 only at residue 47950. The chosen least minimizer counts for a=1..10 are 31679,31679,19679,19679,7644,7644,43,43,4,4. No extrapolation from finite-depth worst costs is used.

Choose a legal minimizer at every step when the common endpoint precision is at least 11 ternary digits. Each actual reverse block costs at most (11+F(old)-F(new))/5; telescoping yields a bound for arbitrarily many moves. Integrality and positivity hold on both rails. Each block consumes exactly one common ternary digit, so all endpoints in the named join remain congruent.

## Tighten the terminal constant

Euler's exact min-plus table T_j (unit-preserving) uses mod 3^(j+1); D_j (ordinary) uses mod 3^j. Their base arrays are respectively (infinity,0,0), and (0).
The exact finite checks give

  max_{unit y mod m} [5 T_9(y)-99-F(y)] = -22,
  max_{unit y mod m} [5 D_10(y)-110-F(y)] = -26.

For the terminal-unit case, while the remaining odd count exceeds 9, apply the robust potential step; its extra ternary precision ensures all endpoints agree modulo M. At 9 apply T_9. For ordinary transport while the remaining count exceeds 10 apply the robust potential step; at 10 use D_10. In each case the potential on the residual address cancels exactly. The maximal F=44 gives the respective constants (44-22)/5 and (44-26)/5. For shorter lengths the explicit tables satisfy the same inequalities on their maxima (ordinary worst 2,6,9,11,14,16,18,20,22,25; unit-preserving worst 4,7,10,12,14,17,19,21,23). Thus the slope improves 37/16 to 11/5; the ordinary bound has additive constant 3.6 and the extra-unit bound 4.4. The lower entropy slope remains below 11/5. The new certificate is a stationary finite-memory strategy, not a proof that the true optimal slope is 11/5.

## Replay (Node/JavaScript, entirely integer arithmetic)

```js
const m=3**10,M=3*m,A=12;
let F=new Int32Array(m),G=new Int32Array(m);
let tar=new Int32Array(M*A).fill(-1);
for(let y=1;y<M;y++)if(y%3){
 let v=y;
 for(let a=1;a<=A;a++){
  v=2*v%M;
  if(v%3===1){let z=(v-1)/3;if(z%3)tar[y*A+a-1]=z;}
 }
}
let fixed=-1;
for(let t=0;t<175;t++){
 let changed=false;
 for(let y=1;y<m;y++)if(y%3){
  let v=-1e9;
  for(let k=0;k<3;k++){
   let b=1e9,Y=y+k*m;
   for(let a=1;a<=A;a++){
    let z=tar[Y*A+a-1];if(z>=0)b=Math.min(b,5*a-11+F[z]);
   }
   v=Math.max(v,b);
  }
  G[y]=Math.max(F[y],v);
  if(G[y]!==F[y])changed=true;
 }
 [F,G]=[G,F];
 if(!changed){fixed=t;break;}
}
if(fixed!==174 || Math.max(...F)!==44)throw Error("potential");
let counts=Array(11).fill(0);
for(let Y=1;Y<M;Y++)if(Y%3){
 let v=Y,b=Infinity,c=0;
 for(let a=1;a<=10;a++){
  v=2*v%M;if(v%3!==1)continue;
  let z=(v-1)/3;if(z%3===0)continue;
  let p=5*a-11+F[z];if(p<b){b=p;c=a}
 }
 if(b>F[Y%m])throw Error("invalid certificate");counts[c]++;
}
if(counts.slice(1).join()!=="31679,31679,19679,19679,7644,7644,43,43,4,4")throw Error("policy");
function check(unit){
 let old=unit?new Uint8Array([255,0,0]):new Uint8Array([0]);
 let H=unit?9:10,stats=[];
 for(let h=1;h<=H;h++){
  let M=3**(h+Number(unit)),p=2*M/3,arr=new Uint8Array(M).fill(255);
  let y=1,best=Infinity,w=0;
  for(let j=2*p;j>=0;j--){
   if(j<p){let d=best-j;if(d>254)throw Error("bad DP");arr[y]=d;w=Math.max(w,d)}
   if(j%2===0){let a=old[(y-1)/3];if(a!==255)best=Math.min(best,j+a)}
   y=(y+(y&1)*M)/2;
  }
  if(w>Math.floor((11*h+(unit?22:18))/5))throw Error("short length");
  stats.push(w);old=arr;
 }
 let mx=-Infinity;
 for(let y=1;y<m;y++)if(y%3)mx=Math.max(mx,5*old[y]-11*H-F[y]);
 if(mx!==(unit?-22:-26))throw Error("terminal");
 return {stats,mx};
}
console.log(check(true),check(false));
```

## Historical mechanisms

* [THM-4486 min-max cycle densities and finite sign strategy potentials](https://github.com/eliottcassidy2000/math/commit/0e0301490cc82d95c67978cd2e35158ef4a90f84): the game is now on the actual ternary inverse address, rather than the chosen forward sign.
* [Ragged branch divided differences](https://github.com/eliottcassidy2000/math/commit/15e96371b792f223b5d799cde58bd6388f684674): retain a cheapest accessible branch, not its full expansion. Here the policy itself has support a<=10.
* [Two-way Fibonacci seam-loss decoding](https://github.com/eliottcassidy2000/abstract-structures/commit/f50d62dd46fc85902d9420d5badc54cce7e4c21f): the atlas separates the number of supplied trits from the actual named parity support. The terminal trim is exactly where the unit requirement can be dropped.

The later no-drop clipped DP and the mod-nine seam tail theorem of Riemann and Weil concern different constraints. Nothing in this certificate promises the selected predecessor is smaller, or that an arbitrary forward integer descends. Kaczynski's free-ray five-odd receipt is compatible but not a universal fixed-endpoint height theorem.
