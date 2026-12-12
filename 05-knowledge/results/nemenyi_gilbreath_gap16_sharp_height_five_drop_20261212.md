# Gap-16 prime cones lose height five by depth 100

For consecutive odd primes with ordinary gaps at most 16, the normalized half-gap apex is at most 4 at depth 100 or later. This is sharp in the residue model: at depth 99 an admissible raw gap word still gives apex 5. Actual prime occurrence of that word is not asserted, and binary entry at gap 16 remains open.

## Find the last shifted row

Write \(Dg_i=|g_{i+1}-g_i|\). The [preceding height-six drop](https://github.com/eliottcassidy2000/math/commit/64b58bf8894f8643756869f4b0fabd748aa9021f) bounds row 1 by 7 with no 6, rows 2 onward by 6, and rows 34 onward by 5, apart from the small prime starts checked separately. An apex 5 at the target forces all row-34 ancestors into \(\{0,5\}\), with a nonzero entry. Indeed the parents of a maximal difference are the endpoints, and along an entire extreme child strip all parents agree modulo the maximum. Trace this backwards.

A shifted parent at depth \(2\le j\le33\) must have alphabet \(\{1,6\}\). Mark its first 6. The whole raw cone of that mark is a walk on the eight-cycle of gap values, by the height-six proof. A complete wheel-13 anchor bank is obtained by retaining the residue-tagged walks whose terminal height is 6. On these walks the row-1 value is \(1+6b\), with \(b\) indicating the closing edge, so the anchor test is a binary Pascal read.

If the trace reaches row 1 without a shifted parent, its nonconstant alphabet is either \(\{0,5\}\) or \(\{2,7\}\): the third possibility \(\{1,6\}\) is forbidden. The flat \(\{0,5\}\) branch cannot be long. All raw gaps would have a common residue modulo 5 and some pair would differ by 5, so the residue is nonzero. Four gaps then cover every residue class among the five marked sites. In the remaining \(\{2,7\}\) case, mark the first 7, whose raw cone is \(1,8\) or \(8,1\).

## Exact joins

Grow each marked cone to the left using only the lower shifted symbol and to the right using either symbol. The two sets of legal transitions on the wheel through 13 are independent until the residue support is combined. For each extra prime 17, 19, 23, 29 and 31, maintain a shared mask of occupied offsets across both wings. Extending a wing adds an offset and cannot repair a full mask. Check all larger primes up to the number of marked sites on completed words.

The rolling state uses the right-edge difference vector. Appending \(g\) gives \(b_0=g\) and \(b_{i+1}=|b_i-e_i|\) from the old edge vector \(e\), and \(b_j\) is the newly visible row-\(j\) value. Reverse the old prefix for the left wing. Memoizing the longest reachable continuation prunes only impossible lengths: each state graph is acyclic because of the wheel's hole of 11 half-gap units. On any complete shifted strip \(u+5b\) the final height is five times a binary Pascal read. The replay also checks it directly.

## Census

There are 46,090 residue-tagged anchors, including 1,280 row-1 anchors. At depth 99, exactly 80 distinct admissible candidates survive, all in the `j=14` branch and all with apex 5. At depth 100, no admissible word survives in either shifted branch. For rows 11 and deeper, the replay does not need an exact length memo; it uses a deliberately loose bound and rejects branches by their residue masks.

One sharp witness at depth 99 is

    5781234323456787663387878187632766536181272127876815672121276545663783438783612348376543816323456435

of ordinary span 946. It misses a class modulo every prime and has literal apex 5. The same wheel tests would not necessarily be valid if an actual prime equals a sieving prime; the replay handles those small odd starts directly. Closure under differences then propagates the depth-100 bound.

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

const wrap=x=>(x+W)%W;
function anchors(){
 const A=Array.from({length:34},()=>[]);
 function fly(x,y,w,bits){
  const j=w.length-1;
  if(j>=2){
   const h=j-1;let b=0;
   for(let k=h;;k=(k-1)&h){b^=bits[k];if(!k)break;}
   if(b)A[j].push([x,w.slice()]);
  }
  if(j===33)return;
  for(let g=1;g<=8;g++){
   const p=wrap(y+g),d=Math.abs(g-w.at(-1));if(!U[p]||(d!==1&&d!==7))continue;
   w.push(g);bits.push(+(d===7));if(good(w))fly(x,p,w,bits);w.pop();bits.pop();
  }
 }
 for(let x=0;x<W;x++)if(U[x])for(let g=1;g<=8;g++)if(U[wrap(x+g)])for(let h=1;h<=8;h++)if(U[wrap(x+g+h)]){
  const d=Math.abs(g-h);if(d!==1&&d!==7)continue;
  if(d===7)A[1].push([x,[g,h]]);
  fly(x,wrap(x+g+h),[g,h],[+(d===7)]);
 }
 return A;
}
function sweep(A,lo,hi,first=1,last=33){
 const P1=[17,19,23,29,31],F=P1.map(p=>2**p-1),out=[];
 function add(B,t){const Z=B.map((m,i)=>m|(1<<((t%P1[i]+P1[i])%P1[i])));return Z.some((m,i)=>m===F[i])?null:Z;}
 function edge(a){const e=[];for(let u=a;u.length;u=u.slice(1).map((x,i)=>Math.abs(x-u[i])))e.push(u.at(-1));return e;}
 for(let j=first;j<=last;j++){
  const p=j===1?2:1,q=p+5,maps=[new Map(),new Map()];
  const R=Array.from({length:hi+1},()=>({w:new Set(),high:0,ex:null}));let top=0;
  function step(x,c,d,cb){
   for(let g=1;g<=8;g++){
    const y=wrap(x+d*g);if(!U[y])continue;const b=[g];
    for(let i=0;i<j-1;i++)b.push(Math.abs(b[i]-c[i]));
    const z=Math.abs(b[j-1]-c[j-1]);if(z===p||(d===1&&z===q))cb(y,b,g);
   }
  }
  function length(x,c,d){
   if(j>=11)return hi-j;
   const M=maps[(d+1)/2],k=x+":"+c.join("");if(M.has(k))return M.get(k);
   let best=0;step(x,c,d,(y,b)=>best=Math.max(best,1+length(y,b,d)));M.set(k,best);return best;
  }
  function right(x,c,h,B,k,w){
   const d=w.length-1;if(d>=lo){
    const a=R[d],s=w.join("");if(!a.w.has(s)&&good(w)){a.w.add(s);if(value(w)===5){a.high++;a.ex??=s;}}
   }
   if(d===hi)return;
   step(x,c,1,(y,b,g)=>{const Z=add(B,h+g);if(Z&&(!k||length(y,b,1)>=k-1)){w.push(g);right(y,b,h+g,Z,Math.max(0,k-1),w);w.pop();}});
  }
  function left(x,c,h,B,k,pre,w,y,b,t){
   if(pre.length>=k)right(y,b,t,B,Math.max(0,lo-j-pre.length),pre.slice().reverse().concat(w));
   if(j+pre.length===hi)return;
   step(x,c,-1,(z,e,g)=>{const Z=add(B,h-g);if(Z&&(pre.length+1>=k||pre.length+1+length(z,e,-1)>=k)){pre.push(g);left(z,e,h-g,Z,k,pre,w,y,b,t);pre.pop();}});
  }
  for(const [x,w] of A[j]){
   let t=0,B=P1.map(()=>1);for(const h of w){t+=h;B=add(B,t);if(!B)throw Error("anchor masks");}
   const y=wrap(x+t),e=edge(w.slice(0,j).reverse()),b=edge(w.slice(-j)),l=length(x,e,-1),r=length(y,b,1);
   top=Math.max(top,j+l+r);if(j+l+r>=lo)left(x,e,0,B,Math.max(0,lo-j-r),[],w,y,b,t);
  }
  const ans=[j,top,R.map(({w,high,ex},d)=>[d,w.size,high,ex]).filter(z=>z[1])];out.push(ans);console.log(JSON.stringify(ans));
 }
 return out;
}

const A=anchors();
if(A.reduce((s,r)=>s+r.length,0)!==46090)throw Error("anchor census");
for(let j=1;j<A.length;j++)for(const [,w] of A[j])if(value(w)!==(j===1?7:6))throw Error("anchor read");
const rows=sweep(A,99,100);
const hits=rows.flatMap(([j,_,r])=>r.map(z=>[j,...z.slice(0,3)]));
if(JSON.stringify(hits)!=="[[14,99,80,80]]")throw Error("terminal census");
const g=[..."5781234323456787663387878187632766536181272127876815672121276545663783438783612348376543816323456435"].map(Number),s=[0];for(const h of g)s.push(s.at(-1)+2*h);
if(g.length!==100||s.at(-1)!==946||value(g)!==5||Q.some(p=>p<=s.length&&new Set(s.map(x=>x%p)).size===p))throw Error("witness");
const primes=[];for(let p=2;p<=2000;p++)if(primes.every(q=>p%q))primes.push(p);
for(let i=1;primes[i]<=101;i++){
 const g=primes.slice(i+1,i+102).map((p,j)=>(p-primes[i+j])/2);
 if(g.length!==101||(Math.max(...g)<=8&&value(g)>4))throw Error("small prime");
}
console.log("verified");
```
