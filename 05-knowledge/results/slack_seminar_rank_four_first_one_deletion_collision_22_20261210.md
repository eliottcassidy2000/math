# The first rank-four one-deletion collision has 22 sites

The [rank-four ordered-history collision](slack_seminar_rank_four_flag_collision_four_color_rigidity_20261210.md) needs at least 42 sites in its four-color family, but one-mark blindness alone needs less. Among **dimension-four dependency codes** the first one-deletion collision is at 22 sites. The two-mark deck separates this pair, so the result does not lower the bound for full history collisions.

The two generator-column multiplicity arrays in order \(1,\ldots,15\) are
\[
 (4,3,0,3,0,3,1,2,0,0,1,1,0,2,2),
 \qquad(4,3,0,3,0,2,0,3,2,1,1,2,0,0,1).
\]
Both give even codes of dimension four and minimum distance eight. The weight ledger is \(1+3z^8+3z^{10}+4z^{12}+3z^{14}+2z^{16}\), and the entire one-deletion decks agree. But the two-deletion ledger whose nonzero weights are \(8,8,12\) appears 19 times on the first side and 21 on the second. This also proves inequivalence without relying on a search for an isomorphism.

## Exhaustion through 21

Zero generator columns are detected from the one-deletion deck: deleting one retains all 16 codewords, while deleting a nonzero column retains only eight. Remove the zero columns and their corresponding deck entries; every remaining shortening has the same word weights as before. Thus a smaller collision cannot be created by zero padding.

Choose a basis greedily in the generator label space, each new label maximizing multiplicity outside the span of the earlier labels. Relabel this basis as \(1,2,4,8\). Its four multiplicities are positive and nonincreasing. For every other nonzero label \(x\), its multiplicity is at most that of the highest bit of \(x\), since it was outside the span when that basis label was chosen. This normal form need not be unique; imposing these necessary bounds cannot discard any equivalence class.

The replay enumerates exactly this bounded set of multiplicity vectors, checks that their XOR with multiplicity is zero (even code) and checks all 15 nonzero word weights are at least four. A deck key includes the unmarked ledger and all shortened ledgers with their multiplicities. The comparison of two candidates with the same key tests all possible linear changes of basis; it builds the images one at a time and checks the entire span at each step. Equality of all labeled codeword weights under a linear map is equivalent to coordinate equivalence, because the inverse binary transform recovers each generator-column multiplicity. Hence keeping just one representative per deck key is safe until finding a witness.

| Length | Valid bounded presentations | Distinct keys |
|---:|---:|---:|
| 8 | 1 | 1 |
| 9 | 34 | 2 |
| 10 | 78 | 9 |
| 11 | 157 | 18 |
| 12 | 335 | 50 |
| 13 | 629 | 96 |
| 14 | 1334 | 207 |
| 15 | 2387 | 378 |
| 16 | 4556 | 722 |
| 17 | 7596 | 1240 |
| 18 | 13147 | 2200 |
| 19 | 20807 | 3638 |
| 20 | 33719 | 6102 |
| 21 | 51692 | 9770 |

There are no valid presentations below length 8. At 22 the program stops after finding the displayed pair. This is a finite rank-four theorem, not an enumeration across all dimensions. In particular it is compatible with the previously observed 12-site collision at higher dependency dimension.

```js
const search=(max)=>{
const par=x=>(x^(x>>1)^(x>>2)^(x>>3))&1,P=Array.from({length:16},(_,i)=>i),O=[3,5,6,7,9,10,11,12,13,14,15];
const X=P.map(i=>P.filter(j=>i&&j&&par(i&j))),Y=P.map(i=>P.filter(j=>j&&!par(i&j)));
function same(a,b){function f(img,k){if(k===4)return true;let sz=1<<k;for(let v=1;v<16;v++)if(!img.includes(v)&&img.every((x,j)=>a[sz+j]===b[x^v])&&f(img.concat(img.map(x=>x^v)),k+1))return true;return false;}return f([0],0);}
const out=[];
for(let n=4;n<=max;n++){
let valid=0,leaf=0,ans=null,v=Array(16).fill(0);const keys=new Map();
function go(j,rem,xor){if(ans)return;if(j===O.length){leaf++;if(rem||xor)return;const w=X.map(L=>L.reduce((a,j)=>a+v[j],0));if(w.slice(1).some(x=>x<4))return;valid++;
const raw=w.slice(1).sort((a,b)=>a-b).join(",");
const D={};for(let i=1;i<16;i++)if(v[i]){let k=Y[i].map(x=>w[x]).sort((a,b)=>a-b).join(",");D[k]=(D[k]||0)+v[i];}
const key=raw+":"+Object.keys(D).sort().map(k=>k+"/"+D[k]).join(";"), old=keys.get(key);
if(!old)keys.set(key,{v:[...v],w});else if(!same(w,old.w))ans={n,left:old.v,right:[...v],w};
return;}
const x=O[j], top=1<<(31-Math.clz32(x));for(let z=0;z<=Math.min(rem,v[top]);z++){v[x]=z;go(j+1,rem-z,(z%2)?xor^x:xor);}}
for(let a=1;a+3<=n;a++)for(let b=1;b<=a&&a+b+2<=n;b++)for(let c=1;c<=b&&a+b+c+1<=n;c++)for(let d=1;d<=c&&a+b+c+d<=n;d++){
 v[1]=a;v[2]=b;v[4]=c;v[8]=d;
 go(0,n-a-b-c-d,(a%2)^((b%2)*2)^((c%2)*4)^((d%2)*8));
}
out.push({n,leaf,valid,keys:keys.size,ans});if(ans)break;
}
return out;
};
const r=search(22), a=r.at(-1).ans;
if(!a || a.n!==22)throw Error('wrong first collision');
console.log(r);
```
