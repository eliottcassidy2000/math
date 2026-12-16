# Length 72: exact read-count versus modulus frontier

For the hard landing-4 length-72 tape from the [veto-bank calculation](https://github.com/eliottcassidy2000/math/blob/5b75e56dddb89de7ff1be7fcc125518860059bb6/research/collatz-length72-sharp-five-read-bank-and-unique-even-four.md), allow one square flag modulo any prime power with underlying prime at least five. Keep the same eight marked Pell base classes. The least possible **largest modulus** is:

| Reads allowed | Least largest modulus | Example |
|---|---:|---|
| 2 | 89 | 59, 89 |
| 3 | 79 | 7, 59, 79 |
| 4 | 79 | the same three suffice |
| 5 | 71 | 7, 13, 29, 59, 71 |

No one read rejects at a modulus at most 121. At ceiling 89 the only winning pair is 59 and 89. At ceiling 79 the optimal three-read banks are exactly 59 and 79 together with one of 7,25,31,49. These are modulus ceilings, not bounds on maximum underlying prime. For example, **121 and 67** are a second two-read certificate, with smaller maximum underlying prime than 59 and 89 if a lift is allowed.

## The common digit in each pair

Write e=r+Mz separately on each marked base. The pair 59 and 89 depends only on z mod 5. The four even bases give allowed sets {1},{3},{1},{3} at 59, against {0,3},{0,2},{0,3},{0,2} at 89. The four odd bases give {2},{4},{2},{4} against {1,4},{1,3},{1,4},{1,3}. Each pair is disjoint on the same base. For 121 and 67 an analogous contradiction occurs on z mod 11. The 11-field reader alone cannot see that digit; the [first lift](https://github.com/eliottcassidy2000/math/blob/fa9d1e019fa32a98724235ca877f1223413a9b98/research/collatz-three-tapes-first-lift-smaller-vetoes.md) matters because the 67 reader shares it.

## Replay

Use the arithmetic setup and construction of bs in the [length-72 source](https://github.com/eliottcassidy2000/math/blob/219c732aa8bad022c0f6ce8e22df840646080876/research/gauss-collatz-length72-veto-sharp-71-common-exponent-ceiling.md), omitting its driver. The replay checks square residues including zero and uses the first Pell return up to overall sign. For each base, it projects private digits before exact CRT feasibility. The moduli exhaust the model through 121: primes at least five, and 25,49,121. No table seam is assumed. These are local vetoes, not a new length exclusion.

```js
const tape=[4,72,48,"-306268680271111559090901","001110101111111000101101101101100011011111001110111111100010111111101011",7,"2281197858113038187080539","-864633781809219128134428"];
const [F,A,B,ph]=v_classes(tape),base=getJoint(ph);

function pbank(depth,cap){
return bs.filter(x=>x[0]<=cap).map(([p])=>{
 const q=p**depth,Q=BigInt(q),sq=new Uint8Array(q),V=[];let x=1,y=1,d=0;
 for(let i=0;i<q;i++)sq[i*i%q]=1;
 do{V.push(y*y%q);[x,y]=[(5*x+12*y)%q,(2*x+5*y)%q];d++;}while(!((x===1&&y===1)||(x===q-1&&y===q-1)));
 return [p,Q,d,BigInt(d),V,sq];
});
}
const roots=getJoint(ph),lcm=(a,b)=>a/gd(a,b)*b;
function branches(S){
 let res=0;for(let [r,M] of roots){let R=S.map(([p,Q,d,D,V,sq])=>{
 let k=Number(D/v_gcd(M,D)),a=Number(v_mod(A*F,Q)),b=Number(v_mod(B*F,Q)),h0=Number(r%D),h=Number(M%D),s=[];
 for(let u=0,e=h0;u<k;u++,e=(e+h)%d)if(sq[(a*V[e]+b)%Number(Q)])s.push(u);return [k,s];});
 let feasible=R.every(([k,s])=>s.length);
 if(feasible&&S.length>1){
 let G=R.map(([k],i)=>R.reduce((a,[m],j)=>i===j?a:lcm(a,gd(k,m)),1));
 let Z=R.map(([k,S],i)=>[...new Set(S.map(a=>a%G[i]))]);function d(i,acc){if(i===Z.length)return true;return Z[i].some(z=>acc.every((a,j)=>(z-a)%gd(G[i],G[j])===0)&&d(i+1,[...acc,z]));}feasible=d(0,[]);
 }
 if(feasible)res|=1<<Number(r%2n);
 }return res;
}

const T=[...pbank(1,121),...pbank(2,11)].sort((a,b)=>Number(a[1]-b[1]));
function search(size,max){
 const out=[];
 for(let k=0;k<T.length&&!out.length;k++){
  if(T[k][1]>BigInt(max))break;
  function rec(i,W){
   if(W.length===size-1){const Z=W.concat([T[k]]);if(!branches(Z))out.push(Z.map(r=>Number(r[1])));return;}
   for(let j=i;j<k;j++)rec(j+1,W.concat([T[j]]));
  }rec(0,[]);
 }return out;
}
const pair=search(2,121),triple=search(3,89),four=search(4,89),five=search(5,89);
if(search(1,121).length||JSON.stringify(pair)!=='[[59,89]]'||!four.length||four[0].at(-1)!==79||!five.length||five[0].at(-1)!==71)throw Error('frontier');
if(JSON.stringify(triple)!=='[[7,59,79],[25,59,79],[31,59,79],[49,59,79]]')throw Error('triple frontier');
const J2=T.filter(z=>z[1]===121n||z[1]===67n);
if(branches(J2)||J2.some(z=>!branches([z])))throw Error('lifted pair');
```
