# The p=31 endpoint graph loses a four-cycle pattern when the folded marks are kept

The [signed endpoint graph](https://github.com/eliottcassidy2000/math/blob/d9eee02799ec60c08b9f04cc7feada75dc22d3d0/research/lonely-runner-p31-signed-endpoint-cycle-gates.md) marks an arrow i→j by z=v_j/v_i mod 31 and its positive cost B(z). In a possible counterexample each of the fifteen folded classes occurs once. A simple directed cycle needs more than product congruence and the cost bound: its successive partial products may not repeat **even up to sign** before returning to the start.

Imposing that condition removes the four-edge multiset **{−15,−15,−2,−2}** from the previous eight. This has a direct reason: −15 and −2 have the same folded multiplier since 15≡−2⁻¹ modulo 31. More precisely the two multipliers are opposite folded steps (15·2≡−1). A cyclic word with both types must switch between them at least once, returning to the original folded class after those two steps. Both multisets at length three survive. The exact locally feasible distinct multisets at lengths 2 through 7 number **0,2,7,23,101,275**.

A second immediate veto follows from B(z): only the signed −2 move has B(z)<17. A cycle lying in one speed band of ratio at most 17/15 must therefore use only cheap −2 edges. Five consecutive such edges return to the same folded class but reverse its sign, since (−2)^5≡−1 mod 31. No such cycle exists. More generally every run of cheap edges has length at most four, so a circuit with c cheap edges and k edges requires c≤4(k−c).

## Exact finite replay

These are counts of label multisets realizable in the conservative **local** cycle test, not counts of speed tuples or proof of a gate. The local conditions are sufficient to choose speeds around an isolated cycle: if the product of positive thresholds B(z)/15 is less than one, choose real successive ratios strictly above those thresholds with product one. Approximate a sufficiently large common scaling of the resulting speeds by positive integers in the prescribed signed residue classes; the strict inequalities persist. The unused folded classes and all other time tests are not included.

```js
const Z=[];for(let r=2;r<=15;r++)Z.push([-r,16*r-31],[r,465-16*r]);
const mod=x=>(x%31+31)%31,fold=x=>Math.min(mod(x),31-mod(x));
const want=[0,2,7,23,101,275],words=[0,9,76,660,7212,50512];
for(let n=2;n<=7;n++){
 const cap=15**n,S=new Set();let count=0;
 function go(a,prod,B,seen){
  if(a.length===n){if(prod===1&&B<cap){S.add(a.slice().sort((a,b)=>a-b).join(","));count++;}return;}
  for(const [z,b] of Z){
   if(B*b>=cap)continue;
   const q=mod(prod*z),f=fold(q),end=a.length+1===n;
   if(end?q!==1:seen>>f&1)continue;
   go([...a,z],q,B*b,seen|1<<f);
  }
 }
 go([],1,1,2);
 if(S.size!==want[n-2]||count!==words[n-2]||n===4&&S.has("-15,-15,-2,-2"))throw Error("cycle census");
}
```

This borrows the [balanced-prime palette placement check](https://github.com/eliottcassidy2000/math/blob/dd295fedad1c0522634e613df8ff7099458eca16/research/gilbreath-two-hit-balanced-palette-geometric-slack.md): a return in the label product is not enough; the intermediate vertices must be distinct on the actual marked quotient. The p=31 gate remains open.
