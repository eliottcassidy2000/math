# Two tiny local vetoes prevent a double square through reverse depth 18

Use the same depth-64 triple-free forward classes and the same definition of a [new conditional receipt](./collatz-new-ternary-phase-square-repair-length-twelve.md): without choosing the ternary lift independently, it must cover a cylinder not contained in the root-only receipt union at that budget. For each budget through 18, **none of those new conditional receipts can have both a square smaller rival and a square raw chord n+T^t(n)**.

The cheap proof only needs three marked residues. Reverse-source mod 8 rejects most words. Every word remaining at budget 18 lands either after forward prefix `1` or after `1101`.
- At `1`, the raw chord (5n+1)/2 is *always* 3 mod 5, independent of the smaller source. This strengthens the original two-word mod-5 veto.
- At `1101`, the raw chord is (43n+23)/16. Among the remaining words the compatible n lies in 0, 1, 3, or 6 mod 9. For n divisible by 3 the chord is 2 mod 3; at 1 mod 9 the chord is 3 mod 9. Both are nonsquares.

At budget 18 this partitions the 1,858 receipts into 1,555 mod-8 rival vetoes, 216 first-landing chord vetoes, and 87 fourth-landing chord vetoes. The checks depend on the marked same-seed cylinder throughout. This excludes the double square only in this particular bounded conditional bank.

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
return [10,11,12,13,14,15,16,17,18].map(R=>[R,find(R)]);
})();
const stats=rows.map(([R,W])=>{
 const counters={rival:0,first:0,fourth:0};
 for(const w of W){
  const Q=2n**BigInt(w.t),a=BigInt(w.a),B=BigInt(w.B),M=BigInt(w.M);
  if(B%Q||a/Q%8n)throw Error("nonconstant rival mod 8");
  const u=Number(((B/Q)*(M/Q)%8n+8n)%8n);
  if(![0,1,4].includes(u)){counters.rival++;continue;}
  if(w.F==="1"){counters.first++;continue;}
  if(w.F==="1101"&&Number(w.m)%9===0&&[0,1,3,6].includes(Number(w.r)%9)){counters.fourth++;continue;}
  throw Error(JSON.stringify(w));
 }
 return [R,W.length,counters];
});
if(JSON.stringify(stats.at(-1))!=='[18,1858,{"rival":1555,"first":216,"fourth":87}]')throw Error(JSON.stringify(stats));
console.log(stats);
```

## Beyond the easy forward-face screen: through depth 22

The first-landing mod-5 screen can be applied **before** any word search (for every odd seed). The fourth-landing mod-9 screen can be applied as soon as the shared phase is known. For longer receipts, use the actual chord and rival simultaneously: if the prefix has y=(3^k x+C)/2^t and the reverse source is z=(a x+B)/M, two squares z=w² and x+y=v² imply

    a·2^t v² − (2^t+3^k)M w² = a C − (2^t+3^k)B.

Divide out the integer gcd before checking square residue sets. The following first-veto census is exact and excludes every new conditional receipt through reverse depth 22. Unlike the first-face screen, the last column uses the joint conic rather than a chord coefficient alone.

| Reverse bound | mod 8 rival | mod 9 conic | mod 25 conic | mod 169 conic | total |
|---:|---:|---:|---:|---:|---:|
| 19 | 2754 | 368 | 176 | 0 | 3298 |
| 20 | 6800 | 946 | 552 | 0 | 8298 |
| 21 | 13227 | 1966 | 1015 | 1 | 16209 |
| 22 | 21407 | 3204 | 1576 | 2 | 26189 |

The benchmark remains new relative to the **unrestricted** root bank. With a double-square benchmark at the root, the root chord is 2n (never square for odd n), so the question changes: any later double-square receipt would count, including one whose phase was already present for an ordinary root-only join.

```js
const sequel=(()=>{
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
function classify(w){
 const Q=2n**BigInt(w.t),a=BigInt(w.a),B=BigInt(w.B),M=BigInt(w.M),p=3n**BigInt(w.k),L=Q+p;
 if(B%Q||a/Q%8n)return {w,type:"variable"};
 const u=Number(((B/Q)*(M/Q)%8n+8n)%8n);if(![0,1,4].includes(u))return{type:"8"};
 let C=0n;for(let i=0;i<w.t;i++)if(w.F[i]==="1")C=3n*C+2n**BigInt(i);
 const gcd=(x,y)=>y?gcd(y,x%y):x<0n?-x:x;let A=a*Q,D=L*M,N=a*C-L*B,G=gcd(A,gcd(D,N));A/=G;D/=G;N/=G;
 for(const m of [9,25,49,121,169,289,361]){const q=BigInt(m),S=new Uint8Array(m);for(let i=0n;i<q;i++)S[Number(A*i*i%q)]=1;let f=false;for(let i=0n;i<q;i++)if(S[Number(((D*i*i+N)%q+q)%q)]){f=true;break;}if(!f)return{type:String(m)};}
 return {w,type:"pass",A:String(A),D:String(D),N:String(N)};
}
let stat=[];for(let R=19;R<=22;R++){
 const W=find(R), rs=W.map(classify);const bad=rs.reduce((z,x)=>(z[x.type]=(z[x.type]??0)+1,z),{});
 const live=rs.filter(x=>x.type==="pass"||x.type==="variable");stat.push([R,W.length,bad,live.slice(0,10)]);if(live.length)break;
}
return stat;
})();
if(JSON.stringify(sequel.at(-1))!=='[22,26189,{"8":21407,"9":3204,"25":1576,"169":2},[]]')throw Error(JSON.stringify(sequel));
console.log(sequel);
```
