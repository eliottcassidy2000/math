# Square-rival receipts grow, but the first landing has a universal chord veto

Extend the [length-12 conditional square repairs](collatz-new-ternary-phase-square-repair-length-twelve.md) at the marked first landing, using the same depth-64 no-111 bank and comparing to the same-budget root union. At budgets 12,...,19 the numbers of conditional first-landing receipts passing the square-rival mod-8 test are **2,4,6,23,42,63,186,331**. Yet none can have a square raw chord, for a reason independent of the entire reverse tape: that chord is (5n+1)/2, hence 3 mod 5. These counts price the enlarged rival bank, not the addition of a second square mark.

The same test generalizes during a completely odd forward run. At position i its raw chord is ((3^i+2^i)n+3^i−2^i)/2^i. Modulo every prime power dividing 3^i+2^i the chord must be −2. Thus a single prime factor congruent to 5 or 7 mod 8 vetoes the chord for **every** seed on that run. At i=1 the prime is 5; at i=2 it is 13. The test examines the prime factors individually, not just one product symbol. To seek both marks on a no-111 class, skip landing 1 entirely and skip landing 2 whenever its prefix is 11. This does not rule out later cooling chords or a square rival without a square chord.

## Exact receipt-count replay

```js
const rows=(()=>{
function find(R,H=64){
 const P=Array.from({length:H+R+1},(_,i)=>3n**BigInt(i)),Q=P.map((_,i)=>2n**BigInt(i));
 const root={};const winners=[];const add=(node,r,k)=>{if(node.f)return;if(!k){node.f=true;delete node.c;return;}const c=node.c??(node.c=[{},{},{}]);add(c[Number(r%3n)],r/3n,k-1);if(c.every(x=>x.f)){node.f=true;delete node.c;}};
 const contains=(n,r,k)=>!!n?.f||(k?contains(n?.c?.[Number(r%3n)],r/3n,k-1):false);
 function inv(a,m){let l=0n,h=1n,x=m,y=a%m;while(y){const q=x/y;[x,y]=[y,x-q*y];[l,h]=[h,l-q*h];}return (l%m+m)%m;}
 const I=Q.slice(0,R+1).map(a=>P.slice(0,R+1).map(m=>m===1n?0n:inv(a,m)));
 const memo=new Map;function live(t,k,run){const id=(t*(H+1)+k)*3+run;if(memo.has(id))return memo.get(id);let v=t===H;if(!v)for(let e=0;e<2;e++)if(!(e&&run===2)&&P[k+e]>Q[t+1]&&live(t+1,k+e,e?run+1:0)){v=true;break;}memo.set(id,v);return v;}
 function check(t,k,C,e,F){
  function walk(n,s,B,w){
   const a=Q[n]*P[k],M=Q[t]*P[s];
   if(s>k&&(a<M||a===M&&B<0n)&&B%P[k]===0n){const m=P[s-k],r=((-B/P[k])*I[n][s-k]%m+m)%m;
    if(!t)add(root,r,s-k);else if(!contains(root,r,s-k))winners.push({F,w,m:m.toString(),r:r.toString(),t,k,s,n,B:B.toString(),a:a.toString(),M:M.toString()});
   }
   if(n===R||Q[R]*P[k]>Q[t]*P[s+R-n])return null;
   return walk(n+1,s,2n*B,w+"0")??walk(n+1,s+1,2n*B-Q[t]*P[s],w+"1");
  }
  let f=null;if(!t||e===1)f=walk(1,0,2n*C,"0");if(!f&&(!t||e===0))f=walk(1,1,2n*C-Q[t],"1");return f;
 }
 check(0,0,0n,-1,"");
 function scan(F,k,C,run){const t=F.length;if(k===R||t===H)return null;for(let e=0;e<2;e++)if(!(e&&run===2)&&P[k+e]>Q[t+1]&&live(t+1,k+e,e?run+1:0)){
  const w=F+e,j=k+e,cc=e?3n*C+Q[t]:C;if(j>=R)continue;
  const g=check(t+1,j,cc,e,w)??scan(w,j,cc,e?run+1:0);if(g)return g;
 }return null;}
 scan("",0,0n,0);return winners;
}
return [12,13,14,15,16,17,18,19].map(R=>[R,find(R)]);
})();

const summary=rows.map(([R,W])=>{let v={},ok=[];
const F=W.filter(w=>w.t===1 && (BigInt(w.B)/2n*(BigInt(w.M)/2n)%8n+8n)%8n===1n);
for(const w of F){const A=BigInt(w.a)/2n,B=BigInt(w.B)/2n,M=BigInt(w.M)/2n;
let p=[5,7,11,13,17,19,23,29,31,37,41].find(p=>{let P=BigInt(p),sq=new Set(Array.from({length:p},(_,i)=>BigInt(i*i%p)));return !Array.from({length:p},(_,i)=>BigInt(i)).some(x=>sq.has(((M*(A*x+B))%P+P)%P)&&sq.has((5n*x+1n)%P*2n%P));});
if(p)v[p]=(v[p]??0)+1;else ok.push(w);}
return [R,F.length,v,ok.slice(0,4),ok.length];});
if(String(summary.map(x=>[x[0],x[1],x[2][5],x[4]]))!==String([[12,2,2,0],[13,4,4,0],[14,6,6,0],[15,23,23,0],[16,42,42,0],[17,63,63,0],[18,186,186,0],[19,331,331,0]]))throw Error(JSON.stringify(summary));
```
