# A four-checkpoint handoff blocks every repeat using only the eleven-phase wheel

The [eleven-phase clock](https://github.com/eliottcassidy2000/math/commit/1dd25f305f7d19b5c10757c2027fb55bcc16a15e) can survive a centered three-checkpoint handoff (p−1,p,p+1) with a single request changed at each toggle. There are 168 successful intercepts and **all 168 need only two toggles per lap**, which is optimal because no fixed palette survives. The [seven-phase two-lap obstruction](https://github.com/eliottcassidy2000/math/commit/c10aa0f00a868b4d92c49a2ecf6733ace6174a14) suggests distinguishing one-lap failure from absence of any repeated schedule.

At eleven, the four-checkpoint handoff (p−1,p,p+1,p+2) blocks even **two aligned consecutive laps**, at every intercept. Only the displayed four-checkpoint placement is tested. In particular every repeat length L with gcd(L,15015)=11 is impossible for that guard, not merely L=11. Any period that reads another prime divisor is a different model.

For each intercept make the complete Boolean relation of one lap, allowing unequal start and end palette. Verify that this relation has no pair of composable edges. Phases with a common stop for every palette can be discarded outright. Stop masks retain all roots, not just the first one at each shift. This is a polynomial-wheel statement, not a bound on the actual Gilbreath wall.

```js
const replay=()=>{
const D=[0,2,6,8,30,32,36,38],N=[60,62,66,68,-30,-28,-24,-22],P=[3,5,7,11,13],Q=15015;
const norm=x=>((x%Q)+Q)%Q;
const shifts=[];
for(let s=0;s<Q;s++){
 if(!D.every(d=>P.some(p=>(s+d)%p===0)))continue;
 const A=D.reduce((m,d,i)=>m|(P.slice(0,4).some(p=>(s+d)%p===0)?1<<i:0),0);
 const B=N.reduce((m,d,i)=>m|(P.some(p=>(s+d)%p===0)?1<<i:0),0);
 shifts.push([s,A,B]);
}
const f=Array.from({length:Q},(_,j)=>norm(norm(j*j)**2+3*j));
const E=Array.from({length:256},(_,e)=>e).filter(e=>!(e&(e>>4)&15));
const banks=E.map(e=>shifts.filter(([s,a,b])=>(a&(255^e))===(255^e)&&(b&e)===e).map(x=>x[0]));
const adj=E.map((e,i)=>E.map((x,j)=>[x^e,j]).filter(([x])=>x===0||(x&(x-1))===0).map(x=>x[1]));

const d=11,R=new Uint16Array(Q);
for(let j=0;j<Q;j++)R[f[j]]|=1<<(j%d);
const U=(1<<d)-1,B=[];
for(let b=0;b<Q;b++){const M=banks.map(B=>B.reduce((m,s)=>m|R[norm(s-b)],0)); if(!M.reduce((x,y)=>x&y,U))B.push([b,M]);}
const out=[];
for(let len=3;len<=11;len++){
 let count=0,waits=0,wit=null;
 const G=Array.from({length:d},(_,p)=>Array.from({length:len},(_,i)=>(p+i-Math.floor((len-1)/2)+d)%d).reduce((s,v)=>s|1<<v,0));
 for(const [b,M] of B){
  const next=G.map((g,p)=>adj.map((l,v)=>l.filter(z=>!((M[v]|M[z])&(v===z?1<<p:g)))));
  const end=[];
  for(let u=0;u<E.length;u++){
   let a=new Set([u]);
   for(let p=1;p<=d&&a.size;p++){const c=new Set();for(const v of a)for(const z of next[p%d][v])c.add(z);a=c;}
   end.push(a);
  }
  if(end.some((S,i)=>S.has(i))){count++;wit??=b;}
  if(end.some(S=>[...S].some(v=>end[v].size)))waits++;
 }
 out.push([len,count,waits,wit]);if(!waits)break;
}
return out;};const ans=replay();if(JSON.stringify(ans)!=="[[3,168,168,86],[4,0,0,null]]")throw Error("lap relations");
```
