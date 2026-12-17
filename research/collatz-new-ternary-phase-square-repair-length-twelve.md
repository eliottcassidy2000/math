# Two square-rival repairs at length 12 for genuinely new ternary phases

The [length-10 new-phase census](./collatz-no-111-first-new-later-ternary-phase-length-ten.md) compares partial certificates at nonzero landings with every short reverse receipt **at the original seed**. Keep the same depth-64 triple-free forward classes. Here a “new phase” means a conditional ternary cylinder containing some seeds missed by the root bank at the same budget. Whole-class receipts are not counted in this comparison.

At budgets 10 and 11 every genuinely new conditional receipt gives its rival **7 mod 8**. At budget 12 exactly two such receipts can have square rivals. Both land at the first shortcut y=(3n+1)/2:

| n phase | Reverse word starting at y | Rival |
|---|---|---|
| 1002 mod 2187 | 001011111101 | (2048n−2877)/2187 |
| 592 mod 2187 | 001101111101 | (2048n−3005)/2187 |

The slopes are <1, the landing is pre-drop, and the first reverse edge is even (the original predecessor is odd). The other new receipt numbers mod 8 are 3, 6, or 7. At 10 there are 3 receipts, at 11 there are 6, and at 12 there are 24 (including earlier lengths and packets whose cylinder partly overlaps others).

### One square is always possible on the same prescribed dyadic class

Fix any depth-64 survivor residue n≡N mod 2^64. For either constant c=2877 or 3005, require the rival z=w². Then
```
n=(2187w²+c)/2048,
w² ≡ (2048N−c)/2187  (mod 2^75).
```
The residue on the right is 1 mod 8, so it is an odd square mod 2^75 (iterated dyadic lifting, or the description of squares in the unit group). Choose any root and vary its integer lift. The formula enforces **both** the original dyadic class and the necessary ternary class on that same integer n. For sufficiently large positive w, this gives infinitely many genuine positive smaller square rivals. It does not mean that every seed in the class has a square rival.

### The second square mark fails already mod 5

If the *raw chord* n+y is also a square v², then (5n+1)/2=v² and
```
4096 v² − 10935 w² = 5c+2048.
```
Modulo 5 this becomes v²=3, impossible for either repair. Therefore **no genuinely new conditional phase through reverse budget 12 carries both a square rival and a square raw chord** in this bank. This does not prohibit a second mark on another landing or a longer incoming word.

### Replay of the short-word classification

The trie marks the union of root cylinders using base-3 digits from least significant upward. A node collapses as soon as its three children are covered. For each early forward prefix, emit exactly the contracting (or favorable equal-slope) reverse receipts with a partial ternary condition that is not contained in this root union. After the forward odd count reaches the budget, partial conditions are impossible. The earlier census’s carry bound applies at the least depth-64 lift.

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
return [10,11,12].map(R=>[R,find(R)]);
})();
const observed=rows.map(([R,W])=>[R,W.length,W.filter(w=>{
 const d=2n**BigInt(w.t), N=BigInt(w.B)/d, D=BigInt(w.M)/d;
 if(BigInt(w.B)%d||BigInt(w.a)/d%8n)throw Error("nonconstant dyadic read");
 return (N*D%8n+8n)%8n===1n;
}).map(w=>w.w)]);
if(JSON.stringify(observed)!=='[[10,3,[]],[11,6,[]],[12,24,["001011111101","001101111101"]]]')throw Error(JSON.stringify(observed));
console.log(observed);
```
