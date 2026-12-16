# Joined collars: exact robust CRT moduli from four factors per hole

Apply the [single-collar redundancy law](https://github.com/eliottcassidy2000/math/blob/7b19d7323abd300732f88778a60c24a366eed30b/research/gilbreath-six-twelve-collar-all-redundancy-primorial-law.md) to the [two joined-collar fixtures](https://github.com/eliottcassidy2000/math/blob/38c50ab8e973959b602e6a34403f987578fbf65e/research/gilbreath-joined-collars-global-cover-minima.md). With the 2/3 phases fixed and R≥4 free-prime factors required per designated hole, the exact minima are:

- A then B at spacing 228: p_(30R−45)#.
- B then A at spacing 192: p_(30R−42)#.

Here p_i is the i-th prime; the modulus includes 2 and 3. No statement for R=2 or 3, and none about the intervening space or primality of the protected endpoints.

For each free prime p, compute the capacity c_p of one legal strike phase. Above half the maximal offset it is always one. The finite table has no zero capacities below the cutoff, and the sums of c_p−1 are 47 and 44 respectively. Thus at least 30R−47 or 30R−44 free primes are required, and choosing the cheapest gives the displayed product lower bound.

To attain it, use the replay to choose one maximal phase at every multi-hit prime such that no hole receives more than four hits. The proposed primorial includes every such prime already at R=4. Each remaining prime in the proposed primorial has unit capacity. Primes below the cutoff with unit capacity are not declared universally legal: first assign each of these small singleton primes to any hole it can legally strike, allowing capacities to be filled. In this fixture they can all be assigned, with every hole still hit at most four times altogether, as the replay below checks. All later primes are universal singletons, so just distribute them across the remaining deficits. This realizes equality at every R≥4. This counts factors that force composite holes, not primes.

```js
const P=[];for(let p=2;p<=500;p++)if(!P.some(a=>p%a===0))P.push(p);
function get(w){const E=[0,4];for(let a of w)E.push(E.at(-1)+6*+a);return {E,H:Array.from({length:E.at(-1)/2},(_,i)=>2*i+2).filter(x=>!E.includes(x)&&x%3!==2)};}
function result(w,v,d){
const A=get(w),B=get(v),E=A.E.concat(B.E.map(x=>x+d)),H=A.H.concat(B.H.map(x=>x+d));
let G=P.filter(x=>x>=5&&x<=Math.max(...E)/2).map((p)=>{
const R=new Map;
for(let i=0;i<H.length;i++){const r=H[i]%p;if(!E.some(x=>x%p===r))R.set(r,[...(R.get(r)??[]),i]);}
let max=Math.max(0,...[...R.values()].map(x=>x.length));
return [p,max,[...R.values()].filter(x=>x.length===max)];});
let C=G.reduce((x,[p,k])=>x+k-1,0),replay=[],best=H.length+1;
const multi=G.slice().sort((a,b)=>b[1]-a[1]||a[2].length-b[2].length),u=H.map(()=>0);
function dfs(i,R){
 if(i===multi.length)return true;
 const [p,c,w]=multi[i];
 for(const row of w)if(row.every(x=>u[x]<R)){
   row.forEach(x=>u[x]++);replay.push([p,H[row[0]]%p]);if(dfs(i+1,R))return true;replay.pop();row.forEach(x=>u[x]--);
 }return false;
}
for(let r=1;r<=30;r++){if(dfs(0,r)){best=r;break;}}
return {C,best,n:H.length,rows:G.map(([p,c,w])=>[p,c,w.length]),replay};
}
for(const [x,y,d,C] of [["1212221","1222121",228,47],["1222121","1212221",192,44]]){
 const z=result(x,y,d);if(z.C!==C||z.best>4||z.n!==30||z.replay.length!==z.rows.length||z.rows.some(([p,k])=>!k))throw Error(JSON.stringify(z));
 console.log(z);
}
```
