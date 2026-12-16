# Four admissible chambers over the actual penultimate residue tape

The [verified consecutive-prime window](https://github.com/eliottcassidy2000/math/blob/76a8a2d6b11b073fe02a4d24ee3fe54038fb48fe/research/gilbreath-single-boundary-sign-actual-billion-prime-windows.md) beginning at 514960261 has half-gap residue vector ((14,9,7,6,5,4,3,2)mod16). In its decreasing reference choose the earlier gate (g=(1,5)) and the later gate (h=(3,3)) from the [exact mixed basis](https://github.com/eliottcassidy2000/math/blob/0e7d589753604e3ac5e65c395c302b072c59e6f8/research/gilbreath-actual-penultimate-prime-window-raw-mixed-basis.md). The actual reference uses the decreasing sign at all comparisons except ((6,0)); ties are assigned the decreasing sign.

Each of the four settings has a **strict positive integer tape** sharing that full source vector modulo 16, and every tape is admissible for an odd-prime endpoint tuple. Their half-gap apex residues modulo 16 are ((0,8,0,0)). In particular the lower three bits stay fixed across all four actual integer boards while the mixed fourth bit is nonzero.

| Edits | Half-gap tape | Exact half-gap apex |
|---|---|---:|
| none | 233310, 110985, 50295, 22470, 9765, 3780, 1155, 210 | 1680 |
| (1,5) | 145950, 65625, 28455, 12390, 4725, 420, 2835, 1890 | 840 |
| (3,3) | 201390, 95865, 46935, 25830, 14805, 5460, 1155, 210 | 1680 |
| (1,5) and (3,3) | 171150, 77385, 35175, 17430, 8085, 420, 4515, 3570 | 1680 |

This is a realized comparison on ordinary absolute differences of integer tapes, not just a signed coefficient matrix. Only the original residue source comes from consecutive primes; the four listed lifts are **locally admissible, not certified consecutive-prime packets**.

## Construct within the desired chamber

First prescribe each half-gap modulo 1680 by retaining the actual residue modulo 16 and setting it to zero modulo 105. Forward-propagate signed differences modulo 1680 in each named setting. Backward, reconstruct from the smallest positive apex with the prescribed residue. To invert a row, form the signed prefix sums starting from zero, then choose the least first entry of the prescribed residue making every reconstructed entry positive. This keeps the entire prescribed residue row, and forces all comparisons strict because the constructed outputs are positive. Since the nine endpoint offsets in full units are all multiples of 2, 3, 5 and 7, none of these obstruct the pattern; every larger prime has more residues than there are endpoints.

This is an explicit instance of the [chamber admissibility principle](https://github.com/eliottcassidy2000/math/blob/77cd674039774c22c6897db4043cf89304e83a02/research/gilbreath-frozen-sign-chambers-admissible-prime-gap-lift.md), keeping both the actual prime residue chart and all four edit settings. It does not prove that any signed edit of the original prime window is realized by moving primes.

```js

function gen(){
 const x=[14,9,7,6,5,4,3,2],M=1680, Q=[[],[[1,5]],[[3,3]],[[1,5],[3,3]]];
 const mod=(z,m=M)=>(z%m+m)%m;
 const v=x.map(q=>{let y=0;while(mod(y,16)!==q)y+=105;return y});
 return Q.map(T=>{
  const s=(u,i)=>(u===6&&i===0?1:-1)*(T.some(([a,b])=>a===u&&b===i)?-1:1);
  const R=[v];for(let u=1;u<8;u++){const a=R.at(-1);R.push(a.slice(1).map((z,i)=>mod(s(u,i)*(z-a[i]))));}
  let y=[R[7][0]||M];for(let u=7;u>0;u--){
   let pref=[0];for(let i=0;i<y.length;i++)pref.push(pref.at(-1)+s(u,i)*y[i]);
   const low=1-Math.min(...pref),b=low+mod(R[u-1][0]-low);
   y=pref.map(z=>z+b);
   if(y.some((z,i)=>z<=0||mod(z)!==R[u-1][i]))throw Error("inverse");
  }
  let z=y;for(let u=1;u<8;u++)z=z.slice(1).map((t,i)=>{let a=s(u,i)*(t-z[i]);if(a<=0)throw Error("wrong chamber");return a;});
  const P=y.reduce((a,b)=>(a.push(a.at(-1)+2*b),a),[0]);
  for(const p of [2,3,5,7])if(new Set(P.map(i=>i%p)).size===p)throw Error("blocked");
  return {T,tape:y,z:z[0],digit:z[0]%16};
 })
}

const w=gen();if(String(w.map(a=>a.digit))!=="0,8,0,0")throw Error("digit");
console.log(w);
```
