# At 17 the smallest deep-read budget delays the deadline by one rung

The [adaptive mod-17 antipodal repair](https://github.com/eliottcassidy2000/math/blob/5e02455e32f41a561b3ee209adf71499b8d2545e/research/ramanujan_fermat_antipodal_adaptive_one_shallow_exact_total.md) uses four reports to correct one lie. If at most one query is allowed at each positive lag and the budget is four reports total, the exact deadlines on its trusted present fiber are:

* **Lag 6** if all four reports may use digit seven (deep).
* **Lag 7** if at most three reports may be deep and at most one is shallow. Digit five already suffices for the shallow one; allowing digit six instead does not reduce the deadline.

These deadlines allow feedback after each reply and allow skipping lags. They do not assume that the only useful phases are the original two phase types. In particular lags divisible by four may distinguish two different antipodal pairs before digit seven, even though they never split an antipodal pair at the targeted precision. The exact residue replay below includes them.

## Arithmetic table used by the decision recursion

Use the [eight-state example](https://github.com/eliottcassidy2000/math/blob/ccf3de6fa18dfee09db55f251481472bf1631f29/research/fermat-equal-present-two-lag-sharp-antipodal-transition.md), with p=17, d=8, B=445440, e=1. The fixed present fiber through z=1 gives z^8≡1 mod 17^4 because a(17²z)≡1 mod 17^4 for every z on it. Thus each square residue can be replaced by its Teichmüller lift through four digits. This leaves all delayed log-ratio digits unchanged up to digit seven: perturbing z by 17^4 changes the quadratic term by a multiple of 17^8, and the linear and cubic terms even later. Expand log a(y)=Ly+Cy²+Gy³+… as in the cited proof; terms beyond cubic do not contribute at the tested precisions. Log is an isometry on the true ratio range, so equality of log-ratio report residues is the same observation partition as equality of the original reports. Impossible replies can be represented by one extra symbol, which costs a lie under every live state.

## Exact finite replay

A state records each candidate's remaining lie allowance along the **actual** query path, the next available lag, and the two budgets. Negative candidates are eliminated. We try each choice of next lag and permitted depth, and require success for every valid or impossible reply. Stopping with one live candidate succeeds. Trying a shallower precision is unnecessary for the lower bound because a deeper permissible report can always be truncated. The tested state values (next-candidate action may differ by reply) give impossibility at lag 5 with four deep and lag 6 with three deep plus one sixth-digit read, and constructions at the stated deadlines.

```js
const p=17,z=[...new Set(Array.from({length:8},(_,i)=>(i+1)**2%17))];
const pow=(a,e,m)=>{let r=1n; while(e){if(e&1n)r=r*a%m;a=a*a%m;e>>=1n;}return r;};
const P=t=>t;
const p7=17n**7n,phi=16n*17n**6n,mod=x=>(x%p7+p7)%p7, div=(x,d)=>mod(x*pow(d,phi-1n,p7));
const L=div(16n+3n*445440n,24n),C=div(-16n-15n*445440n,2880n),G=div(16n+63n*445440n,181440n);
let shallow=5;
const table=new Map();
function obs(t,d,z){
 const key=[t,d,z,shallow].join(',');
 if(table.has(key))return table.get(key);
 let q=pow(4n,BigInt(t),p7), u=17n**2n*pow(BigInt(z),17n**6n,p7)%p7;
 let v=mod((q-1n)*L*u+(q*q-1n)*C*u*u+(q*q*q-1n)*G*u**3n) %17n**BigInt(d===1?shallow:7);
 table.set(key,String(v));return String(v);
}
function can(H,s,d,f=1){const M=new Map();let n=0;function go(t,rr,s,d){if(rr.filter(x=>x>=0).length<=1)return true;if(t>H||s+d===0)return false;const key=[t,...rr,s,d].join(',');if(M.has(key))return M.get(key);n++;
for(let j=t;j<=H;j++){for(let dep=1;dep<=2;dep++){if(!(dep===1?s:d) )continue;const opts=z.map(v=>obs(j,dep,v));const replies=[...new Set(opts.filter((v,i)=>rr[i]>=0)),'*'];if(replies.every(r=>go(j+1,rr.map((x,i)=>x-(opts[i]===r?0:1)),s-(dep===1),d-(dep===2)))){M.set(key,true);return true;}}}M.set(key,false);return false;}return [go(1,z.map(()=>f),s,d),n];} 
shallow=5;
if(can(5,0,4)[0] || !can(6,0,4)[0] ||
   can(6,1,3)[0] || !can(7,1,3)[0]) throw Error("deadline");
shallow=6;
if(can(6,1,3)[0]) throw Error("sixth-digit lower bound");
```

This is a finite scheduling optimum for a named residue fiber, not an arbitrary-prime claim or a reconstruction of the invisible inversion side. For comparison, the [mixed-slope deadline](https://github.com/eliottcassidy2000/math/blob/e86d946b7edb4db09ecb2f4dcc188a46177401bd/research/fermat-mixed-slope-noisy-deadline-and-exact-fixed-budget.md) has a globally separating resonant phase and therefore a different cost/delay trade-off.
