# Most sharp one-loss prefixes in the four nesting counterexamples pay two reserves forever

The [one-prime look-ahead](https://github.com/eliottcassidy2000/math/blob/d173cd1452fb73b2ffaa8b5a9f2819cadeaa8fe8/research/gilbreath-shift-fifteen-one-prime-lookahead-nesting-frontier.md) constructs a sharp-cap opening that pays just one reserve forever if all of its assignments stay frozen. Across *all* sharp-cap openings of those same four base classes, the permanent penalty is **one or two**, depending only on what the first bank did with prime 163. This is a physical residue distinction: two first banks can protect exactly the same one-loss sites and have identical size and cap, yet one costs a full extra prime on every later upgrade.

| Base class | Penalty one | Penalty two | Common factor |
|---|---:|---:|---:|
| 105444218…, 180114633…, 276717310… each | 127616885 | 6930699304 | 93! |
| 115744111… | 128981611 | 7080281779 | 94! |

Thus only about 1.8% of minimum-size, minimum-cap physical banks have the cheaper frozen upgrade. The factorial counts assignments of the distinct singleton labels, not orderings of a bank.

## Why the future cost is fixed already

Let a site be low if it starts with only one divisor. The first eight small reserve labels 113 through 157 must make a disjoint rainbow matching of low sites: saving eight is necessary, and neither 163 nor 167 can cover two low sites together. All ten early labels are physically present because the minimum cap offers exactly the minimum needed number of primes. Once these eight doubles are assigned, primes 163 and 167 each have to protect distinct remaining low sites. Prime 167 is necessarily a singleton. Prime 163 may be a true singleton, or may pair its low site with a depth-two site: the latter option is available exactly at low sites {3,5,6,165,167}. This second contact is invisible to the first budget but useful at every later budget. Every other used reserve lies above the interval length and is a singleton permanently.

There is no hidden penalty from overlapping incidences. The eight original pairs are disjoint at low sites; the two leftover low sites each receive exactly one first-stage contact. If 163 also hits a depth-two site, that is its only extra contact and it does not touch the other eight paired choices. From the second loss budget onward every stored contact is useful. Filling with the next available singleton primes thus pays exactly one penalty if that extra contact exists, and two otherwise; the universal maximum-saving constraint proves sharpness. At each later budget the cap is also sharp for the chosen first bank, since the old bank was an initial prime prefix and the added singletons can use the next primes in order.

For the census the replay counts the eight-color matching options, of which there are 798526 for each class. For each matching, take ordered distinct choices from the available low sites for 167 and 163. If U and V are their allowed sets and G⊂V is the subset yielding a future second contact, the multiplicities before assigning the larger singleton labels are |U||V|−|U∩V| in total and |U||G|−|U∩G| in the lower-penalty class. This counts frozen divisor covers only, not prime endpoints.

```js

const S=["105444218720505187697860336410884988326952133","180114633706432652547716264530048736325885553","276717310961387024036924669692583592489540343","115744111070402560080508270757486291531965543"], H=[0,15,32,54,77,92,125,140,155,170],X=Array.from({length:169},(_,i)=>i+1).filter(x=>!H.includes(x));
const prime=p=>p>=2&&Array.from({length:Math.max(0,Math.floor(Math.sqrt(p))-1)},(_,i)=>i+2).every(d=>p%d);
const A=Array.from({length:107},(_,i)=>i+3).filter(prime), B=[113,127,131,137,139,149,151,157,163,167];
const match=[[163,2,165],[157,5,162],[151,3,154],[149,9,158],[137,6,143],[139,8,147],[131,11,142],[127,14,141],[113,17,130]];
const want=[[103,248,249],[103,249,250],[103,248,249],[104,248,249]];
const legal=(p,x)=>H.every(h=>(h-x)%p!==0);

const all=Array.from({length:16000},(_,j)=>110+j).filter(prime), singles=all.filter(p=>p>170);

function count(s){
 const D=new Map(X.map(x=>[x,A.filter(p=>(s+2n*BigInt(x))%BigInt(p)===0n).length]));
 const lone=X.filter(x=>D.get(x)===1),Q=B.slice(0,8).map(p=>[p,X.filter(x=>D.get(x)===1&&D.get(x+p)===1&&legal(p,x))]).sort((a,b)=>a[1].length-b[1].length);
 const U=x=>legal(167,x),V=x=>legal(163,x),G=x=>V(x)&&X.some(y=>y!==x&&(x-y)%163===0);
 const W=Array(170).fill(0).map((_,x)=>[+U(x),+V(x),+(U(x)&&V(x)),+G(x),+(G(x)&&U(x))]);
 const initial=lone.reduce((s,x)=>s.map((v,i)=>v+W[x][i]),[0,0,0,0,0]),used=new Uint8Array(170);
 let M=0,total=0,good=0;
 function go(j,u,v,w,g,z){
  if(j===Q.length){M++;total+=u*v-w;good+=u*g-z;return;}
  const [p,L]=Q[j];for(const x of L){
   const y=x+p;if(used[x]||used[y])continue;used[x]=used[y]=1;
   const [a,b,c,d,e]=W[x],[f,h,i,k,l]=W[y];go(j+1,u-a-f,v-b-h,w-c-i,g-d-k,z-e-l);used[x]=used[y]=0;
  }
 }
 go(0,...initial);return {M,total,good,bad:total-good,lone:lone.length,g:lone.filter(G)};
}

const F=S.map(x=>count(BigInt(x)));
const X0=[798526,7058316189,127616885,6930699304,111],X1=[798526,7209263390,128981611,7080281779,112];
for(let j=0;j<4;j++){
 const {M,total,good,bad,lone,g}=F[j],want=j===3?X1:X0;
 if([M,total,good,bad,lone].join()!==want.join()||g.join()!=="3,5,6,165,167")throw Error("census");
}
```
