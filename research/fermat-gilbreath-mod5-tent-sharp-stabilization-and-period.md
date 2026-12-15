# The width-thirteen mod-5 tent: sharp stabilization and least correction period

[Shannon's exact eventual law](https://github.com/eliottcassidy2000/math/commit/52f5588b54dda9aa81c4d32a224a393ca96c7d61) has scale slopes 62 if 3 does not divide s and 50 otherwise, with correction 26m(s) selected by words 87 and 155. Its sufficient cutoff 195195 can be made sharp: **the law holds at every s>=16017 and fails at exactly 50 positive scales**. Also **15015 is the least period** of m(s), not just one working period.

At s=16016, selected word 87 uses translation 12012 and span 1305304. Word 812, with normalized shape (3,3,2,0,3,7,2,7,3,0,2,3,3), has sum 38, uses translation 3003 and gives the actual minimum span 1295294. Both remain wheel-admissible; at primes (2,3,5,7,11,13) the two prefix-residue counts are respectively (1,2,4,1,1,1) and (1,2,3,1,1,1). This is the last strict failure in the exhaustive comparison, not an actual consecutive-prime witness.

## Exhaustive search certificate

The width-thirteen increment magnitudes are fixed. Use exactly the 1024 signed templates and wheel tests in Shannon's proof. Sort by shape sum T, precompute each nondividing prime's allowed normalized translations as a bitmask, and at each scale test only a contender with sT+13<=the predicted half-span. For such a contender, its translation need not be tested past floor((predicted half-span−sT)/13). The divisibility conditions at primes dividing s can be enforced by stepping by their product. At primes not dividing s use the precomputed inverse of s mod p. The theoretical saving bound requires s<=13(m(s)−1) for a strict challenger, so no scale past 195182 can be missed. The enumeration below includes all such scales including ties and all 1024 shapes; it reports the 50 exceptions.

The least-period certificate is separate. Since m is 15015-periodic, any least positive period divides 15015. For shifts 15015/p at p=3,5,7,11,13, the correction differs already at scale residues 2,0,0,0,0. The old and shifted translations there are respectively (9,6), (15015,6006), (15015,2145), (15015,1365), (15015,1155). Hence no proper divisor is a period.

```js
function certify(){
const ps=[3,5,7,11,13],per=15015;
const inc=[0,1,2,3,4,5,5,4,3,2,1,0];
const Z=[];
for(let w=0;w<1024;w++){
 let z=[0],i=0;for(const a of inc)z.push(z.at(-1)+(a?((w>>i++&1)?a:-a):0));
 const mn=Math.min(...z);z=z.map(a=>a-mn);
 const T=z.reduce((x,y)=>x+y,0), masks=ps.map(p=>{
  let mask=0;for(let m=0;m<p;m++){let r=0,v=1;for(let a of z){r=(r+2*(m+a))%p;v|=1<<r;}if(v!==(1<<p)-1)mask|=1<<m;}
  return mask;
 });Z.push({w,T,masks});
}
Z.sort((a,b)=>a.T-b.T);
const selected=[Z.find(x=>x.w===87),Z.find(x=>x.w===155)];
const inv=ps.map(p=>Array.from({length:p},(_,i)=>i===0?0:Array.from({length:p-1},(_,j)=>j+1).find(j=>j*i%p===1)));
function ss(s){let step=1,c=[];for(let j=0;j<ps.length;j++){const p=ps[j],r=s%p;if(!r)step*=p;else c.push([j,p,inv[j][r]]);}return [step,c];}
function first(o,sc,cap){const [step,c]=sc;if(c.some(([j])=>!o.masks[j]))return Infinity;outer:for(let m=step;m<=cap;m+=step){for(const [j,p,a] of c)if(!(o.masks[j]>>((m*a)%p)&1))continue outer;return m;}return Infinity;}
let largest=0,where=[];
const msel=Array.from({length:per},(_,s)=>{const x=first(selected[+(s%3===0)],ss(s),per);if(x>largest){largest=x;where=[s]}else if(x===largest)where.push(s);return x;});
const exceptions=[];let last=0,bestLast=null,num=0,cut=13*(largest-1),tieLast=0;
for(let s=1;s<=cut;s++){const o=selected[+(s%3===0)],m=msel[s%per];if(s>13*(m-1))continue;const sc=ss(s), goal=s*o.T+13*m;let b=goal, bw=o.w,bm=m;
 for(const z of Z){if(z.w===o.w)continue;if(s*z.T+13>goal)break;const cap=Math.floor((goal-s*z.T)/13);const m1=first(z,sc,cap);const val=s*z.T+13*m1;if(val===goal)tieLast=s;if(val<b){b=val;bw=z.w;bm=m1;}}
 if(b<goal){last=s;num++;exceptions.push(s);bestLast={s,bw,bm,b:2*b,o:o.w,m,old:2*goal};}}
return {largest,where,cut,last,bestLast,num,tieLast,exceptions};
}
console.log(certify());
```

The inputs and conclusion are the finite local wheel model only. Neither the cutoff nor the period implies that a minimizing window occurs among consecutive primes or addresses the prime-2 wall.
