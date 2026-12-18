# Deepest single signed regime of the depth-118 short appends

The [signed post-giant transport](./hardy-gilbreath-depth118-signed-transport-after-giant.md) gives the first three drivers after the delayed giant. On the actual 24-site admissible offset bank (all four- and six-subsets), a *single signed affine computation* in the append's left drivers c extends much further. Every gate feeding a right driver before row **104** for four marks or row **97** for six marks has a common sign on the entire bank. At those rows we can write the first sign split as one exact absolute-value term.

Here c_i is the leftmost value at row i of the append-only absolute-difference triangle, zero-indexed. Its entries are in [0,72]. Put D+v·c for the first gate where the sign is not common. Let X+w·c be the next input on its path to the right edge. Then the first split right driver is exactly X+w·c−|D+v·c|. In each case the outer subtraction is positive on every layout.

| Marks | First split gate (output row, old-gap index) | Affected right driver | Negative / zero / positive layouts | Range of gate input |
|---:|---:|---:|---:|---:|
| 4 | (103,100) | 104 | 15 / 0 / 10,611 | −15,156 to 258,180 |
| 6 | (96,91) | 97 | 28 / 0 / 134,568 | −17,217,528 to 134,775,002 |

The signed inputs and next inputs are respectively

    h=4: D=267095, v=(-4951,99,-1,0);
         X=362490, w=(161798,-4852,98,-1).

    h=6: D=137141559, v=(-2923831,125670,-4096,90,-1,0);
         X=216342599, w=(52092857,-2798161,121574,-4006,89,-1).

A witness at the most negative input uses offsets (116,132,134,144) for four marks or (110,114,116,132,134,144) for six. With the initial offset replaced by 6 in each list, the same gate instead attains its most positive input. Relative to blindly continuing its positive sign, the exact maximum correction at the affected right driver is −30,312 or −34,435,056. These are comparisons of a specific later right driver, not subtractions from the original giant.

## Why the prefix certificate is exact

Number old gap columns inward from the seam; in column j the last entry appears at row h+j and is that row's right driver. Proceed by column, and within a column by increasing depth. Each comparison uses the previous column's value and the present column's previous depth (on column zero, the other input is the append-only c_t). Before a sign split, store each as a constant plus a coefficient vector. A box bound of 72 times the sum of absolute coefficients typically certifies the sign immediately. At exceptional gates enumerate just the finite append-only vectors to certify or reject a common sign. This order checks **all** gates that can feed any earlier right driver. For h=4 only six gates needed the exact vector check, and for h=6 only five did. The genuinely mixed gate is one fold upstream of the first affected right driver, so a final integer range check supplies the formula above.

```js
const w="010000010000111101010010100110101011011010110110110101011010001001110011010110010000010011010101001101110110010000010",F=new Set([108,107,89,88,68,67,51,49,48,47,44,43,41,2]);
let G=(1n<<118n)+1n,E=0n,x=0n,old=[2n*G,x];
for(let i=0;i<w.length;i++){const p=117-i,z=1n<<BigInt(p);G+=(w[i]==="1"?1n:-1n)*(z+E);x-=2n*G;old.push(x);if(F.has(p))E+=z;}
old.reverse();
const ab=x=>x<0n?-x:x, mod=(x,m)=>(x%m+m)%m;
const banned=[[2,1],[3,2],[5,3],[7,2],[11,4],[13,12],[17,4],[19,10],[23,10],[29,22],[31,22]];
const sites=Array.from({length:144},(_,i)=>i+1).filter(j=>banned.every(([p,r])=>Number(mod(old.at(-1)+BigInt(j),BigInt(p)))!==r));
function drivers(h){
 let all=[],sitesUsed=[];
 function rec(A,i){if(A.length<h){for(;i<=sites.length-h+A.length;i++)rec([...A,sites[i]],i+1);return}
 let g=A.map((x,i)=>(x-(A[i-1]??0))/2),c=[];
 while(g.length){c.push(g[0]);g=g.slice(1).map((x,j)=>Math.abs(x-g[j]));}
 all.push(c);sitesUsed.push(A);}
 rec([],0);return [all,sitesUsed];}
function seamRun(h){const [C,S]=drivers(h),d=old.slice(1).map((x,i)=>(x-old[i])/2n).reverse(),V0=Array(h).fill(0);
 let last=null,np=0,checked=[], first=null, output=[];
 outer:for(let j=0;j<d.length;j++){
  const a=[[d[j],V0]];
  for(let t=0;t<h+j;t++){
   const U=j?last[t]:a[t],V=j?a[t]:[0n,Array.from({length:h},(_,i)=>+(i===t))];
   const D=U[0]-V[0],v=U[1].map((x,i)=>x-V[1][i]),bound=72n*BigInt(v.reduce((a,c)=>a+Math.abs(c),0));
   if(v.some(x=>x!==0)&&ab(D)<=bound){
    let l=Infinity,r=-Infinity,il=0,ir=0,neg=0,zero=0,pos=0;
    for(let i=0;i<C.length;i++){const y=v.reduce((a,x,j)=>a+x*C[i][j],0),w=D+BigInt(y);if(w<0n)neg++;else if(w>0n)pos++;else zero++;if(y<l){l=y;il=i;}if(y>r){r=y;ir=i;}}
    checked.push({t,j,D:String(D),l,r,neg,zero,pos});
    if(neg&&pos){
 const X=last[t+1];let near=null,far=null,rootMin=null,rootMax=null;
 if(h+j!==t+2)throw Error("not final fold");
 for(const c of C){let d1=D+BigInt(v.reduce((a,x,i)=>a+x*c[i],0)),v1=X[0]+BigInt(X[1].reduce((a,x,i)=>a+x*c[i],0)),m=v1-ab(d1);near=near===null||m<near?m:near;far=far===null||m>far?m:far;}
 first={t,j,at:t+1,seam:h+j,D:String(D),v,l,r,neg,zero,pos,atLo:S[il],atHi:S[ir],X:[String(X[0]),X[1]],endRange:[String(near),String(far)]};break outer;}
    if(!neg)a.push([D,v]);else a.push([-D,v.map(x=>-x)]);
   }else{np++;if(D>=0n)a.push([D,v]);else a.push([-D,v.map(x=>-x)]);}
  }
  last=a;output.push([h+j,a.at(-1)[0].toString(),a.at(-1)[1]]);
 }
 return {h,n:C.length,np,checked,first,output};
}
const R=[seamRun(4),seamRun(6)].map(r=>r.first);
if(R.map(x=>[x.at,x.seam,x.neg,x.zero,x.pos,Number(x.D)+x.l].join()).join("|")!==
"103,104,15,0,10611,-15156|96,97,28,0,134568,-17217528")throw Error("first fold");
```

These are exact results for the synthetic depth-118 tape and the specified short-offset bank, not an all-tape signed regime or an actual-prime claim.
