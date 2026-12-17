# Exactly which selected Paley windings save physical edges

Complete [Euler's selected-winding examples](https://github.com/eliottcassidy2000/math/blob/21737d351f0f4a35ec9bd06b7d41f9a95cfa9c6a/research/paley-seven-selected-winding-physical-edge-budget.md) over all integral forms, and extend the distance ladders uniformly to effective coefficient modulus at least eight.

Use his coordinates u,v. For a nonzero integral form a*u+b*v, identify multiples and overall sign. The exact physical-edge budgets at distances 1,…,6 fall into three cases:

| Direction of (a,b), up to sign and scaling | Fewest reads at distances 1 through 6 | Number attaining each optimum |
|---|---|---|
| (0,1), (1,−1), (1,0) | 3,6,9,13,18,21 | 7,14,7,7,21,1 |
| (1,−2), (1,1), (2,−1) | 5,8,12,15,19,21 | 49,126,140,63,21,1 |
| all other directions | 5,8,12,15,19,21 | 42,126,140,63,21,1 |

Thus there are exactly **three integral directions** where a single winding reduces the one-error budget below twelve reads. Three further directions change only the number of optimal *clean* five-edge banks, not the minimum. This is about those two geometric homology marks, not arbitrary projections of a count.

## The finite direction cut

The signed dual-cycle census has exactly nine primitive winding vectors up to sign:
```
(0,1), (1,-1), (1,0), (1,1), (2,1), (3,1), (1,2), (2,3), (1,-2).
```
An integral nonzero linear form can annihilate at most one of these directions. If it annihilates none, all periods' constraints remain. The table follows by testing each of the nine possible omissions of an entire direction, not enumerating infinite many forms. The directions whose shortest representative cycles have length six are exactly the first row's annihilated directions; length ten gives the second row; length fourteen gives no change even in cardinality of optimum families. The finite enumeration retains the actual physical mask of each cycle before grouping their windings.

For a form over Z/q, divide a,b,q by their common gcd; the resulting q' is the effective modulus and the remaining row is unimodular over Z/q'. Two primitive winding directions can both vanish under this row only if their determinant is 0 mod q': the row extends to an invertible 2-by-2 matrix, so every annihilated vector lies in one cyclic coordinate summand. The largest absolute determinant between any pair of the nine displayed directions is **7**, from (3,1) and (2,3). Thus at effective modulus q'≥8, at most one direction can vanish; the mask family equals that of an integral form annihilating precisely that direction, or of a generic integral form. Every row of the table transfers **including** the number of attaining banks. This does not erase the small-modulus phenomena; q'≤7 can have multiple distinct integral directions identified on reduction.

## Replay (same physical cycle masks as the source)

```js
const census=()=>{
const C=[[1401833,[0,-1,12]],[16889,[0,-1,8]],[739803,[1,-1,12]],[1133507,[1,0,10]],[289235,[1,0,10]],[1993675,[1,1,14]],[1705433,[0,-1,10]],[1977843,[1,0,14]],[1117691,[-1,-1,12]],[14779,[0,-1,10]],[1736091,[0,-1,14]],[733593,[1,-1,10]],[751521,[1,0,12]],[1144249,[1,-1,12]],[1127297,[1,0,8]],[266641,[1,0,6]],[1383339,[2,1,12]],[284585,[1,1,10]],[1971081,[1,1,10]],[1007499,[0,1,14]],[1942153,[1,0,10]],[1956555,[1,0,14]],[557209,[1,0,6]],[1940723,[3,1,14]],[1673891,[2,1,10]],[829619,[2,1,10]],[573155,[1,1,12]],[1700577,[2,1,12]],[839921,[2,1,10]],[1959089,[1,1,12]],[575137,[1,1,8]],[1230009,[1,0,10]],[1502355,[2,1,12]],[1228027,[1,0,14]],[1479889,[2,1,10]],[1213057,[1,1,6]],[499435,[-1,0,14]],[514259,[1,1,12]],[249475,[0,1,10]],[499857,[1,1,8]],[517801,[1,2,12]],[243393,[0,1,10]],[248189,[0,-1,12]],[497941,[1,0,10]],[515885,[1,1,14]],[724956,[1,0,12]],[722973,[1,0,8]],[1005685,[2,1,12]],[739812,[1,1,10]],[740901,[1,1,10]],[1007540,[0,1,14]],[1133629,[1,0,10]],[1957173,[1,0,14]],[1383509,[2,1,10]],[1940684,[1,1,12]],[1674589,[2,1,12]],[1117636,[1,1,8]],[1116677,[1,1,6]],[1956596,[-1,0,14]],[1383316,[0,1,10]],[1133564,[1,2,12]],[1673884,[0,1,10]],[1993716,[1,1,14]],[274388,[1,1,10]],[272405,[1,1,6]],[1502061,[2,3,14]],[289260,[1,2,10]],[1502380,[0,1,12]],[290349,[1,2,10]],[831309,[0,1,12]],[829580,[0,1,8]],[1977804,[1,2,12]],[1976845,[1,2,10]],[1243900,[-1,-1,14]],[588004,[-1,0,10]],[1735269,[0,1,12]],[1227972,[-1,0,10]],[15941,[0,1,8]],[573148,[-1,1,12]],[571677,[1,1,10]],[589605,[1,2,12]],[1244477,[1,1,14]],[1227525,[1,2,10]],[14724,[0,1,6]],[501615,[-1,-1,14]],[499886,[-1,-1,10]],[1479918,[-2,-1,12]],[267887,[-1,0,10]],[1479471,[0,1,12]],[266670,[-1,0,8]],[1213118,[-1,-1,10]],[1127358,[-1,0,12]],[243454,[0,-1,14]],[1942903,[-1,0,14]],[558951,[-1,0,10]],[557222,[-1,0,6]],[1971319,[1,1,12]],[1705446,[0,1,10]],[1704487,[0,1,8]],[1971126,[-1,1,12]],[993270,[0,1,14]],[991287,[0,1,10]],[734823,[-1,1,12]],[733606,[-1,1,10]],[749663,[1,0,12]],[1143367,[1,1,10]],[1700574,[0,1,14]],[282711,[1,1,8]],[839886,[0,1,10]],[1987151,[1,2,12]],[1958735,[1,1,14]],[573791,[1,1,10]],[1229639,[1,2,10]],[516439,[1,2,12]],[16838,[0,1,6]],[1229958,[-1,0,8]],[1987982,[-1,0,12]],[1401879,[0,1,10]],[1959054,[-1,1,12]],[1701151,[0,1,14]],[1144198,[-1,1,10]],[17927,[0,1,6]],[517782,[-1,0,12]],[284566,[-1,1,10]],[575134,[-1,1,10]],[751518,[-1,2,14]],[15994,[0,-1,10]],[734808,[1,-1,10]],[749664,[1,0,8]],[1127488,[1,0,6]],[1143416,[1,1,10]],[1987184,[1,0,10]],[267856,[1,0,6]],[1383530,[2,1,10]],[282728,[1,1,6]],[1971272,[1,1,8]],[1005642,[0,1,10]],[1942856,[1,0,10]],[589594,[1,0,12]],[558936,[1,0,8]],[1674594,[2,1,10]],[1940274,[1,1,12]],[831346,[2,1,12]],[571682,[1,1,8]],[573792,[1,1,6]],[1701152,[0,1,10]],[841520,[0,1,10]],[1244418,[1,1,10]],[1213760,[1,1,6]],[1502034,[0,1,12]],[1479440,[0,1,8]],[1227578,[1,2,12]],[1229688,[1,2,10]],[497962,[-1,0,10]],[248130,[0,1,8]],[515858,[-1,1,12]],[501584,[1,1,10]],[516456,[1,2,10]],[241920,[0,1,6]],[272426,[-1,-1,6]],[1116730,[-1,-1,8]],[1976882,[-1,0,10]],[722978,[-1,0,6]],[1993738,[-1,-1,10]],[1133570,[-1,0,6]],[290322,[-1,0,8]],[740890,[-1,1,10]],[1401896,[0,1,8]],[991240,[0,1,6]],[1704472,[0,1,6]],[17976,[0,1,6]]], expected=[[1,0,0,[[3,7],[6,14],[9,7],[13,7],[18,21],[21,1]]],[1,0,2,[[3,7],[6,14],[9,7],[13,7],[18,21],[21,1]]],[1,0,3,[[3,7],[6,14],[9,7],[13,7],[18,21],[21,1]]],[2,1,0,[[5,42],[8,126],[12,140],[15,63],[19,21],[21,1]]],[2,1,2,[[3,7],[6,14],[9,7],[13,7],[18,21],[21,1]]],[2,1,3,[[3,7],[6,14],[9,7],[13,7],[18,21],[21,1]]],[2,1,4,[[5,49],[8,126],[12,140],[15,63],[19,21],[21,1]]],[3,1,0,[[5,42],[8,126],[12,140],[15,63],[19,21],[21,1]]],[3,1,3,[[3,7],[6,14],[9,7],[13,7],[18,21],[21,1]]],[3,1,4,[[3,7],[6,14],[9,7],[13,7],[18,21],[21,1]]]];
const F=(1<<21)-1,pop=new Uint8Array(F+1);
for(let x=1;x<=F;x++)pop[x]=pop[x>>1]+(x&1);
function one(a,b,q,d){
 const bad=new Uint8Array(F+1);
 for(const [m,[u,v,L]] of C){
  if(!(q?(a*u+b*v)%q:a*u+b*v))continue;
  const k=L+1-d;if(k<=0){bad[0]=1;break;}
  for(let s=m;s;s=(s-1)&m)if(pop[s]===k)bad[s]=1;
 }
 let best=-1,n=0;
 for(let s=0;s<=F;s++){
  if(!bad[s])for(let t=s;t;t&=t-1)if(bad[s^(t&-t)]){bad[s]=1;break;}
  if(bad[s])continue;
  if(pop[s]>best){best=pop[s];n=0;}
  if(pop[s]===best)n++;
 }
 return [best<0?null:21-best,n];
}

const term=(a,b)=>a<0||a===0&&b<0?[-a,-b]:[a,b], canon=(u,v)=>term(v,-u);
const S=new Map();for(const [_,[u,v,L]] of C){const x=canon(u,v),k=x.join();if(!S.has(k)||L<S.get(k)[2])S.set(k,x.concat(L));}
const R=[...S.values()].sort((a,b)=>a[2]-b[2]||a[0]-b[0]||a[1]-b[1]).map(([a,b,L])=>[[a,b],L,Array.from({length:6},(_,i)=>one(a,b,0,i+1))]);return R;
};
const out=census();
if(JSON.stringify(out)!=="[[[0,1],6,[[3,7],[6,14],[9,7],[13,7],[18,21],[21,1]]],[[1,-1],6,[[3,7],[6,14],[9,7],[13,7],[18,21],[21,1]]],[[1,0],6,[[3,7],[6,14],[9,7],[13,7],[18,21],[21,1]]],[[1,-2],10,[[5,49],[8,126],[12,140],[15,63],[19,21],[21,1]]],[[1,1],10,[[5,49],[8,126],[12,140],[15,63],[19,21],[21,1]]],[[2,-1],10,[[5,49],[8,126],[12,140],[15,63],[19,21],[21,1]]],[[1,-3],14,[[5,42],[8,126],[12,140],[15,63],[19,21],[21,1]]],[[2,1],14,[[5,42],[8,126],[12,140],[15,63],[19,21],[21,1]]],[[3,-2],14,[[5,42],[8,126],[12,140],[15,63],[19,21],[21,1]]]]")throw Error("direction profile");
```
