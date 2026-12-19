# Ternary five-read feedback helps at every positive symmetric noise rate

Answer the question in [Weil's ternary five-read witness](https://github.com/eliottcassidy2000/math/blob/f7397adc83837d3c331f101ff83775966f8cf8ec/research/weil-symmetric-broadcast-four-read-barrier-five-read-ternary.md). A fair root is broadcast down the full depth-two ternary tree (nine leaves), with the same symmetric edge flip probability 0<p<1/2. Let λ=1−2p. With exactly five named leaf observations, the **Bayes success gain over the best fixed bank** is
```
3 p²(1−p)² λ⁴,                 0<λ²≤1/2,
p²(1−p)² λ²(1+λ²),           1/2≤λ²<1.
```
The two formulas agree at the boundary. Both are positive. At p=1/3 the first gives 4/2187 as in the original example. The switch is in the **optimal fixed allocation**: (2,2,1) for higher noise, (3,1,1) for lower noise. The optimal adaptive success polynomial does not change at that switch.

## Exact dynamic program

Use t=p/(1−p)∈(0,1). For a branch whose observed values have z zeros and o ones, its unnormalized likelihood given root state b∈{0,1} is t^(o+b)+t^(z+1−b). The denominator for five reads, including the fair root, is 2(1+t)^8. Matched leaves within a branch are exchangeable even after previous reads. Thus a state is just the sorted triple of (z,o) pairs. At five readings, take the larger of the two root likelihood products. Earlier, maximize over the branches with an unread leaf, summing the two continuation values. This is an unnormalized Bayes recursion: the two branches of a query already have their exact probabilities in the leaf weights. For a fixed bank, the only allocations are (3,2,0),(3,1,1),(2,2,1), so take the same terminal decisions and sum over the predetermined query order.

The resulting adaptive numerator in increasing powers of t is
```
2,16,44,24,84,24,44,16,2
```
on the entire open interval. The gain numerator is 4t²(1−t)²(1+t²) below the switch t=3−2√2, and 6t²(1−t)^4 above it. Divide by 2(1+t)^8 to get the formulas.

## Whole-interval certificate, not a noise grid

Use s=t+1/t, which decreases from infinity to 2 as t increases. There are just two sign boundaries needed by the recurrence certificate: s=6 and s=1+√5. One is the best fixed shape switch; the other changes a terminal Bayes decision for a suboptimal fixed shape. Choose the candidate polys at exact rational t=1/10,1/4,1/2 respectively. For **every** comparison at **every** visited state, strip off powers of t and 1−t (positive on the open interval). Nonnegative coefficients certify the sign immediately. The only nontrivial residuals in the code, up to a positive monomial or factor 2, are:
- 1−2t−2t²−2t³+t⁴ = t²(s²−2s−4), or its negative;
- 2+2t−16t²+2t³+2t⁴ = 2t²(s²+s−10), used only for s>6;
- 2−12t+2t² = 2t(s−6), or its negative;
- 2−2t+2t², always positive.

Thus exact arithmetic at the rational probes only chooses which policy expressions to check; these factorizations certify all comparisons throughout their respective intervals. At either endpoint the value follows by continuity of a finite max/sum. This answers the nine-leaf five-read problem, not the asymmetric sampling exponent or the binary depth-four seven-read gap.

```js
function replay(){

const add=(a,b)=>Array.from({length:Math.max(a.length,b.length)},(_,i)=>(a[i]??0)+(b[i]??0));
const neg=a=>a.map(x=>-x);
const sub=(a,b)=>add(a,neg(b));
const mul=(a,b)=>{const v=Array(a.length+b.length-1).fill(0);a.forEach((x,i)=>b.forEach((y,j)=>v[i+j]+=x*y));return v;};
const T=i=>[...Array(i).fill(0),1];
const ev=(a,t)=>a.reduceRight((f,x)=>f*t+x,0);
const leaf=(S)=>[0,1].map(r=>S.reduce((a,[z,o])=>mul(a,add(T(o+r),T(z+1-r))),[1]));
const branches=[0,1,2],canon=S=>S.map(a=>a.slice()).sort((a,b)=>a[0]-b[0]||a[1]-b[1]);
function run(num,den){
 const M=new Map(),comps=[];
 function pick(A){let b=A[0];for(const a of A)if(sign(sub(a,b),num,den)>0n)b=a;comps.push(...A.map(a=>sub(b,a)));return b;}
 function f(S,k){S=canon(S);const key=S.flat().join("")+k;if(M.has(key))return M.get(key);
  const ans=!k?pick(leaf(S)):pick(branches.filter(i=>S[i][0]+S[i][1]<3).map(i=>[0,1].reduce((v,j)=>add(v,f(S.map(([z,o],s)=>[z+ +(s===i&&j===0), o+ +(s===i&&j===1)]),k-1)),[0])));
  M.set(key,ans);return ans;
 }
 function h(S,L){if(!L.length)return pick(leaf(S));return [0,1].reduce((v,j)=>add(v,h(S.map(([z,o],s)=>[z+ +(s===L[0]&&j===0), o+ +(s===L[0]&&j===1)]),L.slice(1))),[0]);}
 const D=[[0,0],[0,0],[0,0]],opt=f(D,5),F=[[0,0,0,1,1],[0,0,0,1,2],[0,0,1,1,2]].map(L=>h(D,L)),locked=pick(F);
 return {opt,F,locked,d:sub(opt,locked),comps:[...new Map(comps.map(a=>[a.join(),a])).values()].filter(a=>a.some(x=>x))};
}

function sign(a, n, d){n=BigInt(n);d=BigInt(d);return a.reduce((s,x,i)=>s+BigInt(x)*n**BigInt(i)*d**BigInt(a.length-1-i),0n);}
function factor(x){
 let a=x.slice();while(a.length>1&&a.at(-1)===0)a.pop();
 if(!a.some(Boolean))return [0];
 while(a[0]===0)a.shift();
 while(a.reduce((s,x)=>s+x,0)===0){let b=[];a.slice(0,-1).reduce((c,u)=>(b.push(c+u),c+u),0);a=b;}
 return a;
}
function good(x,j){let a=factor(x).join();if(factor(x).every(y=>y>=0))return true;
 return ({
 "1,-2,-2,-2,1":[0,1],
 "-1,2,2,2,-1":[2],
 "2,2,-16,2,2":[0],
 "2,-12,2":[0],
 "-2,12,-2":[1,2],
 "2,-2,2":[0,1,2]
 }[a]??[]).includes(j);
}
const panel=[[1,10],[1,4],[1,2]], d0=[0,0,4,-8,8,-8,4,0,0],d1=[0,0,6,-24,36,-24,6,0,0];
const rows=panel.map(([n,d],j)=>{
 const r=run(n,d);
 if(r.comps.some(a=>!good(a,j)))throw Error(JSON.stringify(r.comps.filter(a=>!good(a,j))));
 if(String(r.d)!==String(j?d1:d0))throw Error("gap");
 return [r.comps.length,r.opt,r.F,r.d];
});

return rows;
}
console.log(replay());
```
