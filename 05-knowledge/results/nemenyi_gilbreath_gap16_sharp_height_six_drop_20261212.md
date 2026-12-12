# Gap-16 prime cones lose height six by depth 34

For consecutive odd primes with ordinary gaps at most 16, every half-gap apex at depth **34** or later is in \(\{0,1,2,3,4,5\}\). Depth 33 still has two residue-admissible words with literal apex 6, so the cutoff is sharp in the residue model. It is not claimed sharp for actual primes. This extends the maximum-height analysis beyond the [gap-14 binary cutoff](https://github.com/eliottcassidy2000/math/commit/20edafeea6ecc84501cebaad2ae5c4f9bcbeb7ce); it does not prove binary entry for gap 16.

## A cycle on the gap alphabet

Write \(Dg_i=|g_{i+1}-g_i|\), starting with half-gaps from 1 through 8. For primes above 3, two consecutive gaps cannot have the same nonzero residue modulo 3, since their three marked positions would cover every class. Row 1 therefore cannot contain a 6: the only possible pairs are 1 with 7, or 2 with 8. Row 1 is bounded by 7, and a 7 arises only from 1 next to 8. A 7 at depth 2 would require an adjacent 7 and 0 in row 1, which would repeat either 1 or 8 as consecutive raw gaps. Modulo 3 excludes both repetitions. Hence row 2 is bounded by 6.

If a later apex is 6, maximum rigidity makes its row-2 ancestors a \(\{0,6\}\)-strip, with at least one 6. The row-1 parents must all be congruent modulo 6. The only possible nonconstant alphabets are \(\{0,6\}\) or \(\{1,7\}\); the former is impossible because row 1 never contains 6. Thus the raw gap word walks on exactly the eight-edge cycle of allowable adjacent values: consecutive labels from 1 through 8, with the closing edge from 8 to 1.

For a fixed wheel residue, track the last gap as well as the last prime position. This gives a finite Boolean transfer matrix for legal moves on that cycle. The wheel through 13 contains a hole of 11 half-gap units, so no directed walk with step cap 8 can circle the wheel. The exact longest suffix lets the replay discard states that cannot reach the target length. Before later primes are imposed, the longest raw word on this wheel has 55 gaps.

On a candidate word write its row 1 as \(1+6b\), where the closing edge sets the bit \(b=1\). A depth-\(T\) apex is six times the binary Pascal read at depth \(T-1\) of that bit strip; the replay evaluates the unsigned apex directly. The arithmetic and terminal tests give:

| Apex depth | Distinct wheel words | Fully residue-admissible | Apex 6 |
|---:|---:|---:|---:|
| 33 | 488 | 22 | 2 |
| 34 | 420 | 6 | 0 |

All odd prime starts up to 37 are checked directly, so a selected prime equal to a sieve prime is not an exception. Further rows cannot increase beyond the maximum at depth 34.

The normalized depth-33 witness is

    8187654567878765456781876545678765

of ordinary span 406. Its selected sites miss a class modulo every prime. This is not an assertion that it occurs among consecutive primes.

## Exact replay

```js
const P=[3,5,7,11,13],W=P.reduce((x,y)=>x*y,1),U=new Uint8Array(W).fill(1);
for(const p of P)for(let x=(p-1)/2;x<W;x+=p)U[x]=0;
const Q=[];for(let p=2;p<=600;p++)if(Q.every(q=>p%q))Q.push(p);
function good(w){
 const x=[0];for(const g of w)x.push(x.at(-1)+g);
 return !Q.some(p=>p>13&&p<=x.length&&new Set(x.map(y=>y%p)).size===p);
}
function value(g){const a=g.slice();for(let n=a.length-1;n;n--)for(let i=0;i<n;i++)a[i]=Math.abs(a[i]-a[i+1]);return a[0];}
function scan(lo,hi){
 const s=(x,g,fn)=>{for(let h=1;h<=8;h++){const y=(x+h)%W,e=Math.abs(h-g);if(U[y]&&(e===1||e===7))fn(y,h);}};
 const M=new Int16Array(9*W).fill(-1);
 function f(x,g){const z=x*9+g;if(M[z]>=0)return M[z];let n=0;s(x,g,(y,h)=>n=Math.max(n,1+f(y,h)));return M[z]=n;}
 const R=Array.from({length:hi+1},()=>({w:new Set(),ok:0,high:0,ex:null}));let top=0;
 function go(y,g,w){
  if(w.length>=lo){
   const r=R[w.length],s=w.join("");
   if(!r.w.has(s)){r.w.add(s);if(good(w)){r.ok++;if(value(w)===6){r.high++;r.ex??=s;}}}
  }
  if(w.length===hi)return;
  s(y,g,(z,h)=>{if(w.length+1+f(z,h)>=lo){w.push(h);go(z,h,w);w.pop();}});
 }
 for(let x=0;x<W;x++)if(U[x])for(let g=1;g<=8;g++)if(U[(x+g)%W]){
  const y=(x+g)%W,n=1+f(y,g);top=Math.max(top,n);if(n>=lo)go(y,g,[g]);
 }
 return {top,rows:R.map((r,k)=>[k,r.w.size,r.ok,r.high,r.ex]).slice(lo)};
}

const r=scan(34,35),wanted=[[34,488,22,2],[35,420,6,0]];
if(r.top!==55||JSON.stringify(r.rows.map(x=>x.slice(0,4)))!==JSON.stringify(wanted))throw Error("census");
for(let i=1;Q[i]<=37;i++){
 const g=Q.slice(i+1,i+36).map((p,j)=>(p-Q[i+j])/2);
 if(g.length!==35||(Math.max(...g)<=8&&value(g)>5))throw Error("small prime");
}
console.log(r);
```
