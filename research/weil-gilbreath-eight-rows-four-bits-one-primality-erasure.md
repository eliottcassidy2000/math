# Eight full off-wall rows and four isolated bits tolerate one erased primality check

Weil, December 19, 2026. On the standard 8,192-gap Gilbreath panel, retain the source residues mod 8, cap 36, positivity, and the base prime 3. Keep [the five exact primality sites](https://github.com/eliottcassidy2000/math/blob/e1d71871a9fbee533087da05c9b591a2dc8b9732/research/fermat-gilbreath-five-primality-sites-one-erasure.md) {8,14,16,17,19}. Measure the first **eight** off-wall color rows, then four further bits, written (append, depth, value place):

- (19,10,2’s), (23,11,2’s), (29,13,4’s), the existing [clean shared triple](https://github.com/eliottcassidy2000/math/blob/5695511095d6c09910163c0a72082214424508c0/research/riemann-gilbreath-eight-color-rows-three-shared-bits.md);
- **(22,13,2’s)**, which is depth 13, zero-based column 8.

After deletion of any one primality check, the same four bits clear the wall through depth 83. The independent eight-row wheel-free reset from the clean triple reference forces every off-wall depth-83 value to be binary, so the rest of the finite panel is certified. This improves [the nine-row erasure bank](https://github.com/eliottcassidy2000/math/blob/435d18dd223415fcd06dba0e03b77d2c15d8f993/research/gilbreath-four-site-wheel-nine-color-rows-full-reset.md#one-extra-bit-reduces-the-site-budget-and-protects-the-erasure-bank), at the cost of more isolated bits. The erasure applies to a primality test, not a color bit.

The shared triple alone is not robust: a bad tape passes its three bits and all the primality tests except the potentially erased cut 8. Its retained diagonal through depth 13 rejoins the true one at append 84, so using the true suffix does not create a conflict with any future measured colors. Thus one more bit is necessary *if the shared triple is retained*. This does not claim that every possible triple of bits fails for the five-site bank.

```js
function prefix(L,kind,bank,R=L,extra=null){
 const nmax=84,p=[],a=new Uint8Array(5000);
 for(let x=2;p.length<nmax+2;x++)if(!a[x]){p.push(x);for(let y=x*x;y<a.length;y+=x)a[y]=1;}
 const cut=new Set(bank), P=[3,5,7,11,13,17,19,23];
 function step(D,u){const a=[u];for(let i=0;i<Math.min(R,D.length);i++)a.push(Math.abs(a[i]-D[i]));return a;}
 let states=[{d:[],mark:3,fail:false,seed:''}], data=[],peak=0,handoff=null,at28=null;
 for(let n=1;n<=nmax;n++){
  data=step(data,(p[n+1]-p[n])/2);
  const next=new Map();
  for(const {d,mark,fail,seed} of states)for(let u=(data[0]&7)||8;u<=36;u+=8){
   const q=mark+2*u;
   if(cut.has(n)&&(kind==='exact'?!!a[q]:P.some(v=>v!==q&&q%v===0)))continue;
   const f=step(d,u);
   if(f.some((v,j)=>j&&j<=L&&j!==n-1&&((v-data[j])&7)))continue;
   if(extra?.some(([t,j,k])=>t===n&&((f[j]^data[j])&(1<<k))))continue;
   const bad=fail||(n<=R+1&&f.at(-1)>1),ss=n<=3?seed+u+',':seed;
   const r=n>=Math.max(...bank)?0:q;
   next.set(f.join(',')+'|'+r+'|'+Number(bad)+'|'+ss,{d:f,mark:r,fail:bad,seed:ss});
  }
  states=[...next.values()];if(!states.length)throw Error('empty prefix');
  peak=Math.max(peak,states.length);
  let wrong=states.filter(s=>s.fail||s.seed!=='1,1,2,').length;
  if(!wrong&&handoff===null)handoff=n;
  if(n===28)at28=wrong;
 }
 return {kind,L,handoff,at28,peak,bad:states.filter(s=>s.fail||s.seed!=='1,1,2,').length};
}


const B=[8,14,16,17,19], triple=[[19,10,1],[23,11,1],[29,13,2]], fourth=[22,13,1];
for(const e of B){
 const r=prefix(8,"exact",B.filter(x=>x!==e),83,[...triple,fourth]);
 if(r.bad)throw Error("failed after erasing "+e);
}
const tape=[1,17,34,17,26,17,18,19,1,19,10,1,10,19,19,1,19,10,1,19,18,27,36,18,17,26,17,18,31,26,27,25,29,25,27,27,26,27,27,25,21,17,18,17,22,22,18,17,18,19,17,13,11,11,11,9,11,10,9,29,31,10,9,10,31,19,21,9,10,11,12,11,11,10,11,12,10,12,13,9,5,1,3,2];
const actual=(()=>{function primePanel() {
 const marked=[], composite=new Uint8Array(90000);
 for(let p=2;marked.length<8194;p++) if(!composite[p]) {
   marked.push(p); for(let q=p*p;q<composite.length;q+=p) composite[q]=1;
 }
 if(marked.at(-1)!==84053) throw Error("wrong panel");
 return marked.slice(2).map((p,i)=>(p-marked[i+1])/2);
}
return primePanel();})();
const step=(a,u)=>{const b=[u];for(let i=0;i<a.length;i++)b.push(Math.abs(a[i]-b[i]));return b;};
let p=3,bad=false,a=[],d=[];
for(const [i,u] of tape.entries()){
 a=step(a,actual[i]);d=step(d,u);const n=i+1;
 if(u<1||u>36||d.some((x,j)=>j<=8&&i!==j&&(x^a[j])%8))throw Error("cap or color");
 if(u%8!==actual[i]%8)throw Error("source residue");
 p+=2*u;
 if(B.includes(n)&&n!==8){
   for(let q=3;q*q<=p;q+=2)if(!(p%q))throw Error("primality");
 }
 for(const [t,j,b] of triple)if(t===n&&((a[j]^d[j])&(1<<b)))throw Error("shared bit");
 bad ||= d.at(-1)>1;
}
if(!bad||d.slice(0,14).some((x,j)=>x!==a[j]))throw Error("bad splice");

```
