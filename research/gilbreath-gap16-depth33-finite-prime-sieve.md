# Gap-16 cones lose height six by depth 33 for starts through 10^18

**Finite result.** In a block of 34 consecutive prime gaps at most 16, if the starting prime is at most $10^{18}$, the normalized apex at depth 33 is at most five. Consequently a longer capped block with such a start is also bounded by five at any depth at least 33 **whose depth-33 subcones all start within this range**. The unconditional cutoff remains depth 34. This does not address height five or binary entry.

The [unconditional cap-16 result](https://github.com/eliottcassidy2000/math/commit/64b58bf8894f8643756869f4b0fabd748aa9021f) gives two fully residue-admissible height-six words of 34 half-gaps. Regenerating its cycle walk shows they are precisely the reversals of
\[
\texttt{8187654567878765456781876545678765}.
\]
The ordinary span is 406. A height six forces the complete ancestor gap word onto the eight-cycle: the modulo-three rejection at the first two rows bounds row two by six, and maximal parentage at row two forces row one to use only 1 and 7. This is why sieving just these two words closes the finite branch.

For either word let $u_j$ be its consecutive ordinary offsets, including zero. A proposed start $a$ can only work if all $a+u_j$ are prime. Prime sieving is therefore safe without requiring or testing intervening composites. The CRT wheel through 41 has modulus $304250263527210$ and 18,432 valid classes per orientation. Progress along each valid class in the allowed phase classes for 43. The exact counts of candidates through $10^{18}$ are 22,541,944 forward and 22,542,071 reversed. Each is rejected by a prime at most 571 (at most 401 in the reversed direction).

The replay checks all starting primes up to 600 directly, and candidates that progress through the wheel have no small-prime equality exceptions. The large starts never need to be represented by inexact floating-point arithmetic: for a class $a$ and quotient $j$, evaluate residues as $(a\bmod p)+(304250263527210\bmod p)j\bmod p$, and compute the final allowed $j$ with BigInt.

[The depth-34 cap proof](https://github.com/eliottcassidy2000/math/commit/64b58bf8894f8643756869f4b0fabd748aa9021f) supplies the exhaustive cycle language; the [finite cap-14 offset sieve](https://github.com/eliottcassidy2000/math/commit/e511a7d86766b931a88878cf18e22994cffb5e00) supplies the finite-start strategy. [The height-five certificate](https://github.com/eliottcassidy2000/math/commit/1b96f4f16ee496d9633e66bfde8caaec37dc4744) concerns different, deeper witnesses; the improvement here is the first height-six drop. The exact replay consists of the independent winner census followed by the class sieve.

```js
function replay(){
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
   if(!r.w.has(s)){r.w.add(s);if(good(w)){r.ok++;if(value(w)===6){r.high++;(r.winners??=[]).push(s);}}}
  }
  if(w.length===hi)return;
  s(y,g,(z,h)=>{if(w.length+1+f(z,h)>=lo){w.push(h);go(z,h,w);w.pop();}});
 }
 for(let x=0;x<W;x++)if(U[x])for(let g=1;g<=8;g++)if(U[(x+g)%W]){
  const y=(x+g)%W,n=1+f(y,g);top=Math.max(top,n);if(n>=lo)go(y,g,[g]);
 }
 return {top,rows:R.map((r,k)=>[k,r.w.size,r.ok,r.high,r.winners]).slice(lo)};
}

const r=scan(34,34);if(r.top!==55||r.rows[0][1]!==488||r.rows[0][2]!==22||r.rows[0][3]!==2||r.rows[0][4].join()!=="8187654567878765456781876545678765,5678765456781876545678787654567818")throw Error("winners");
const max=10n**18n, primes=[];for(let p=2;p<=4000;p++)if(primes.every(q=>p%q))primes.push(p);
for(let i=1;primes[i]<=600;i++){
 const g=primes.slice(i+1,i+35).map((p,j)=>(p-primes[i+j])/2);
 if(g.length!==34)throw Error("too few primes");
 if(Math.max(...g)<=8){
  const u=g.slice();for(let n=u.length-1;n;n--)for(let j=0;j<n;j++)u[j]=Math.abs(u[j]-u[j+1]);
  if(u[0]>5)throw Error("small start");
 }
}
function sieve(word){
 const offsets=[0];for(const s of word)offsets.push(offsets.at(-1)+2*+s);
 const masks=new Map(primes.map(p=>{const v=new Uint8Array(p).fill(1);for(const x of offsets)v[(p-x%p)%p]=0;return [p,v];}));
 let mod=1, classes=[0];
 for(const p of primes.filter(p=>p<=41)){
  const v=masks.get(p),tmp=[];for(const a of classes)for(let j=0;j<p;j++){const x=a+mod*j;if(v[x%p])tmp.push(x);}
  classes=tmp;mod*=p;
 }
 const Q=primes.filter(p=>p>43&&p<=571).map(p=>[p,mod%p,masks.get(p)]);
 const C=masks.get(43),m43=mod%43;
 let tried=0,high=0,first=null,live=0;
 for(const a of classes){
  const k=Number((max-BigInt(a))/BigInt(mod)),r=a%43;
  for(let t=0;t<43;t++)if(C[(r+t*m43)%43])for(let j=t;j<=k;j+=43){
   if(j===0&&a<=571)throw Error("exception");
   tried++;
   let dead=false;
   for(const [p,m,u] of Q)if(!u[(a%p+m*j)%p]){dead=true;high=Math.max(high,p);break;}
   if(!dead){live++;first??=(BigInt(a)+BigInt(mod)*BigInt(j)).toString();}
  }
 }
 return {classes:classes.length,mod,tried,high,live,first};
}
const w="8187654567878765456781876545678765";
const out=[sieve(w),sieve([...w].reverse().join(""))];
if(out[0].tried!==22541944||out[1].tried!==22542071||out.some(x=>x.live))throw Error("sieve");
return out;
}
console.log(replay());
```
