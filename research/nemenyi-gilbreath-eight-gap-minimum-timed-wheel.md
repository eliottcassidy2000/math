# Exactly 16 named residue checks for the eight-gap simplex

The [single-span eight-append certificate](https://github.com/eliottcassidy2000/math/blob/3cab4f2bbae1d2435e204d6427bec0353951cd27/research/gilbreath-eight-gap-single-span-simplex-three-prime-wheel.md) uses the wheel {3,5,7} at each of eight positions for the early prefixes. Treat (prime q, position i) as one fixed test: at the ith hypothetical endpoint reject a multiple of q unless it equals q. **Exactly 16 such named tests are necessary and sufficient**, even allowing arbitrary primes in the tests. The optimum is unchanged if the eighth endpoint is not merely bounded by the true endpoint but required to equal it.

The three optimal schedules all use 3 and 5 on positions 1 through 7 and 7 on position 7. For their last test choose one of: 7 at position 1, 7 at position 6, or 11 at position 6. In particular two tests at prime 7 suffice, and a test of 11 can replace the optional use of 7. No test of the eighth endpoint is necessary. After the early 45 prefixes the already proved unguarded simplex result applies.

## Lower bound against arbitrary primes

Every admissible hypothetical endpoint here is an odd integer in a finite interval at most the true eighth endpoint. A named test rejects a tape only if the chosen prime divides a composite endpoint at that stage. Thus every bad tape gives a finite support of tests, and any fixed sufficient schedule meets that support. In particular, a tape with a single composite endpoint equal to a prime power forces a specific named test regardless of all other primes.

The replay lists 14 such singleton witnesses, all with exact eighth endpoint. They force 3 at stages 1,2,3,5,6,7; 5 at stages 1 through 7; and 7 at stage 7. With those 14 installed, the upper-span model has 42,791 remaining tapes, of which 27 fail, giving 17 distinct violation supports. With the eighth endpoint fixed it has 15,178 remaining tapes, of which 12 fail, with seven violation supports. In both models three of the residual supports are {3@4,7@4}, {3@4,11@4}, {3@4,13@4}. Covering them with at most two more tests requires 3@4. The intersection of the uncovered supports after that test is exactly {7@1,7@6,11@6}. This proves optimality and classifies all optimal schedules. The test bookkeeping is a finite set-cover dual on fixed times, not a count of physical queries needed to discover the hypothetical endpoints.

Finally, viewed as an untimed wheel, {3,5,7} is not merely minimal among its own subwheels. Each of 3,5,7 is globally indispensable: the exact-endpoint singleton witnesses include tapes whose only composite endpoint is 9, 25, or 49, respectively. No different two-prime wheel works even if it may use arbitrarily large primes.

## Replay

```js
const mark=new Uint8Array(1000),P=[];
for(let p=2;p*p<1000;p++)if(!mark[p])for(let q=p*p;q<1000;q+=p)mark[q]=1;
for(let p=3;p<1000;p+=2)if(!mark[p])P.push(p);
const rows=[];let E=[];
function fold(d,g){let y=g,z=[y];for(let a of d){y=Math.abs(y-a);z.push(y)}return z;}
for(let n=0;n<=44;n++){
 if(n)E=fold(E,(P[n]-P[n-1])/2);
 rows.push({n,p:P[n],last:P[n+8],E});
}
const forced=[[3,1,2,[9,11,13,19,23,29,31,37]],[5,1,7,[25,29,31,41,43,47,53,59]],[3,2,0,[7,9,11,13,17,19,23,29]],[5,2,6,[23,25,29,31,41,43,47,53]],[3,3,0,[5,7,9,11,13,19,23,29]],[5,3,5,[19,23,25,29,31,41,43,47]],[5,4,4,[17,19,23,25,29,31,41,43]],[3,5,2,[13,17,19,23,27,29,31,37]],[5,5,2,[13,17,19,23,25,29,31,37]],[3,6,1,[7,13,17,19,23,27,29,31]],[5,6,1,[7,13,17,19,23,25,29,31]],[3,7,0,[5,7,13,17,19,23,27,29]],[5,7,0,[5,7,13,17,19,23,25,29]],[7,7,6,[29,31,37,41,43,47,49,53]]];
function factors(v){
 let z=v,a=[];
 for(let q=3;q*q<=z;q+=2)if(z%q===0){a.push(q);while(z%q===0)z/=q;}
 if(z>1&&z<v)a.push(z);
 return a;
}
function violations(path){return path.flatMap((v,i)=>factors(v).map(q=>q+","+String(i+1))).sort();}
function bad(row,path){
 let p=row.p,e=row.E,failed=false;
 for(const x of path){e=fold(e,(x-p)/2);p=x;failed ||= e.at(-1)>1;}
 return failed;
}
const F=new Set();
for(const [q,j,n,path] of forced){
 const r=rows[n],t=q+","+j;
 if(path.length!==8||path.some((x,i)=>x<=(path[i-1]??r.p))||
    path.at(-1)!==r.last||violations(path).join()!==t||!bad(r,path))throw Error("singleton");
 F.add(t);
}
if(F.size!==14)throw Error("singleton count");
for(const exact of [false,true]){
 const types=new Map();let count=0,nbad=0;
 for(const r of rows){
  const V=Array.from({length:(r.last-r.p)/2},(_,j)=>r.p+2+2*j);
  const G=V.map(factors);
  function rec(k,j,p,e,path,Vio,loss){
   if(k===8){count++;if(loss){nbad++;types.set(Vio.slice().sort().join(";"),Vio)}return;}
   for(let i=j;i<=V.length-(8-k);i++){
    if(exact&&((k===7)!==(V[i]===r.last)))continue;
    const ts=G[i].map(q=>q+","+String(k+1));
    if(ts.some(t=>F.has(t)))continue;
    const e1=fold(e,(V[i]-p)/2);
    rec(k+1,i+1,V[i],e1,path.concat(V[i]),Vio.concat(ts),loss||e1.at(-1)>1);
   }
  }
  rec(0,0,r.p,r.E,[],[],false);
 }
 const V=[...types.values()];
 if([count,nbad,V.length].join()!==(exact?"15178,12,7":"42791,27,17"))
  throw Error("residual census");
 const U=[...new Set(V.flat())].sort(),winners=[];
 if(U.some(t=>V.every(a=>a.includes(t))))throw Error("one more test");
 for(let i=0;i<U.length;i++)for(let j=i+1;j<U.length;j++)
  if(V.every(a=>a.includes(U[i])||a.includes(U[j])))winners.push([U[i],U[j]].sort().join("/"));
 if(winners.sort().join(";")!=="11,6/3,4;3,4/7,1;3,4/7,6")
  throw Error("wrong schedules");
}
```
