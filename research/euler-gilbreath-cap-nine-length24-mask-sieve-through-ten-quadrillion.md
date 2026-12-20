# The cap-nine ceiling of 23 holds through 10^16

Use the [40 surviving length-24 marked words](https://github.com/eliottcassidy2000/math/blob/0607e2f2d45eb4d8c2e4bf117a3935f379616d65/research/weil-gilbreath-cap-nine-no-length24-through-quadrillion.md) and [Shannon's shared masks](https://github.com/eliottcassidy2000/math/blob/a54ecc8f3c47a83d8f457136f0bb0b0e35dfe986/research/shannon-gilbreath-length24-shared-selected-site-mask-sieve.md). All marked starts from 2208 through 10^16 are rejected at selected sites; starts from 42 through 2207 are covered by Weil's prior check through 10^15. Therefore the finite ceiling is 23 for starts above 41 through 10^16, with no attainment claim.

The mask sieve retains 4,999,796 group residue classes through prime 41, representing 493,448,109 marked starts in the scanned interval. Eight marks pass the previous cutoff 883. All have blockers at most 1291. The cutoff is necessary: the word `393369939969939993999693969` at phase 1139 and start 9438733564092493 has least selected-site blocker 1291.

For a word's odd representative N with N=2·phase mod 1155, use start N+2310k and shift its whole selected mask by N. For each prime p, table entry r is a bitmap of the words with any shifted selected point vanishing when k=r mod p. Unions occur only between words in the same overlap component. Stop CRT expansion at 41, then clear the corresponding bits with each further prime. A marked start is counted once per word; a shared hit is tested just once per group/phase. The exact stopping test is on the original start coordinate in BigInt. All wheel residues and their step indices are safely within the Number exact-integer range.

## Standalone replay of the grouped scan

Rows are in the order of the prior complete catalog after rejection at 13. Each row gives word, phase, and half-span. The graph of mask overlaps and all prime tables are rebuilt below before scanning.

```js
const rows=[["487815181518762678487848123",4,138],["878151815187626784878481237",8,141],["378151815187626784878481237",13,136],["373215181518762678487848123",16,126],["781518151876267848784812373",16,136],["732151815187626784878481237",19,130],["321518151876267848784812373",26,126],["373218487848762678151815187",178,136],["373218487848762678151815189",178,138],["732184878487626781518151873",181,136],["969396999399939969939963393",212,189],["969396999399939969939963396",212,192],["693969993999399699399633933",221,183],["633969993999399699399633933",227,177],["339336993996993999399969336",751,177],["339336993996993999399969396",751,183],["693369939969939993999693969",751,192],["393369939969939993999693969",754,189],["378151815187626784878481237",838,136],["981518151876267848784812373",839,138],["781518151876267848784812373",841,136],["969396999399939969939963393",982,189],["969396999399939969939963396",982,192],["693969993999399699399633933",991,183],["633969993999399699399633933",997,177],["373218487848762678151815123",1003,126],["373218487848762678151815187",1003,136],["732184878487626781518151237",1006,130],["732184878487626781518151873",1006,136],["732184878487626781518151878",1006,141],["321848784876267815181512373",1013,126],["321848784876267815181518784",1013,138],["218487848762678151815187848",1016,143],["184878487626781518151878489",1018,150],["339336993996993999399969336",1136,177],["339336993996993999399969396",1136,183],["693369939969939993999693969",1136,192],["393369939969939993999693969",1139,189],["984878151815187626784878481",1142,150],["848781518151876267848784812",1151,143]];
function scan(rows,X,top,Q){
const ps=[];for(let p=13;p<=top;p+=2){let yes=true;for(let d=3;d*d<=p;d+=2)if(p%d===0){yes=false;break;}if(yes)ps.push(p);}
let masks=rows.map(([w,s])=>{let N=2*s%1155;if(!(N%2))N+=1155;let o=[N];for(let g of w)o.push(o.at(-1)+2*+g);return o;});
let todo=new Set(masks.map((_,i)=>i)), groups=[];while(todo.size){let S=[[...todo][0]];todo.delete(S[0]);for(let i of S)for(let j of [...todo])if(masks[i].filter(o=>masks[j].includes(o)).length>=26){S.push(j);todo.delete(j);}groups.push(S);}
const wheel=ps.filter(p=>p<=41), block=ps.filter(p=>p>41);let out=[];
for(let S of groups){
let all=(1<<S.length)-1, sites=[...new Set(S.flatMap(i=>masks[i]))];
function table(p){
 let t=new Uint16Array(p), inv=1;while((2310*inv)%p!==1)inv++;
 for(let x of sites){let bits=0;S.forEach((i,j)=>{if(masks[i].includes(x))bits|=1<<j;});t[((p-x%p)*inv)%p]|=bits;}return t;
}
let A=[0],F=[all], W=1;
for(let p of wheel){let Z=table(p),B=[],C=[];for(let i=0;i<A.length;i++){let a=A[i],mask=F[i];for(let d=0;d<p;d++,a+=W){let v=mask&~Z[a%p];if(v){B.push(a);C.push(v);}}}A=B;F=C;W*=p;}
let tab=block.map(table), step=block.map(p=>W%p), count=0,live=0,above=0,max=0,wit=[], unresolved=[];
for(let i=0;i<A.length;i++){let a=A[i], mask=F[i], last=Math.floor((X-a)/W);for(let j=0;j<=last;j++){
 let base=2310n*(BigInt(a)+BigInt(j)*BigInt(W)); let v=mask;S.forEach((s,b)=>{let n=base+BigInt(masks[s][0]);if(n<=BigInt(top)||n>Q)v&=~(1<<b);}); 
 count+=pop(v);for(let k=0;v&&k<block.length;k++){let p=block[k], drop=v&tab[k][(a%p+j*step[k])%p];if(drop){if(p>883)above+=pop(drop);if(p>max){let b=31-Math.clz32(drop);max=p;wit=[String(base+BigInt(masks[S[b]][0])),rows[S[b]][0],rows[S[b]][1]];}v^=drop;}}if(v){live+=pop(v);if(unresolved.length<20)S.forEach((s,b)=>{if(v&(1<<b))unresolved.push([String(base+BigInt(masks[s][0])),rows[s],masks[s]]);});}
}}
out.push({n:S.length,classes:A.length,count,max,above,live,wit,unresolved});
}
return out;
function pop(x){let s=0;for(;x;x&=x-1)s++;return s;}
}
const Q=10n**16n;
const R=scan(rows,Number(Q/2310n),2207,Q);
const wanted=[[9,1200724,157457309,3,1063,0],[3,798966,58787810,0,829,0],[4,250104,15240090,0,643,0],[4,250104,15240092,0,491,0],[3,798966,58788205,3,1063,0],[4,250104,15240009,1,919,0],[9,1200724,157454543,0,883,0],[4,250104,15240051,1,1291,0]];
const actual=R.map(x=>[x.n,x.classes,x.count,x.above,x.max,x.live]);
if(JSON.stringify(actual)!==JSON.stringify(wanted))throw Error("group sieve");
```

This bounds actual finite interior cap-nine runs, not the prime-2 wall.
