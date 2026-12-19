# One integer site defeats several first-cooling registers together

This extends the [67 overlapping-omission witness](https://github.com/eliottcassidy2000/math/blob/6662b3e3212b835f5a2c8f2e70ef342c20d64977/research/gilbreath-same-parity-maximum-different-first-cooling-prime.md). Start the odd-prime tape at 3. Delete {2293,2297} or {2297,2309}. At 2339 the old fronts have length 342 and differ **only** at depth 2, with 2 versus 6. Their common maximum is 8, their complete hot masks (height >=2) agree, and they agree coordinatewise modulo 4. Their last cells agree as well. The next prime, 2341, first cools old depth 5 versus old depth 2.

Write the appended half-gap as y[0], and y[k+1] = |y[k]-x[k]|. The old and appended prefixes are:

| | First eight old cells | First nine appended cells |
|---|---|---|
| A | 3,8,2,2,0,3,1,2 | 1,2,6,4,2,2,1,0,2 |
| B | 3,8,6,2,0,3,1,2 | 1,2,6,0,2,2,1,0,2 |

The missing comparison is 6 vs 2 or 6 in the third old cell. The next old cell is 2, exactly the midpoint of incoming 4 and 0, so the two scalar walks rejoin immediately after that one different output. This is an exact reflection identity, not a parity argument. Later prime appends propagate the discrepancy again; the first full merger is at 2371. This does not test the untouched prime-2 wall.

## Every fixed residue register can miss this, even with a histogram

For an arbitrary modulus m>=2 use A=(M,2,m,m,2+2m,1) and B=(M,2+2m,m,m,2,1), with M>2+2m. They have identical full residues mod m, labeled hot masks, histograms, unique maximum in the same location, and old apex. Append h=M+2+2m. The common fold at old depth 1 arrives at 2+2m; it leaves at 2m or 0, then the next old m makes both folds m. At old depth 3 both folds leave at zero. The first old hot cells to cool were therefore depth 3 and depth 1 respectively. Two different old sites are necessary if the histogram is fixed. Dropping the histogram, take equal fifth cells and get just one difference.

These are realizable fronts of positive integer half-gap tapes: for any positive row x recover a positive predecessor by choosing its entries x[k]+x[k+1], and the last appended gap is x[0]. Iterate this inverse until the empty row. The construction does **not** imply simultaneous realization on prime tapes.

## Replay

```js
const P=[];
for(let n=3;n<=2371;n+=2){
 let ok=true;for(let d=3;d*d<=n;d+=2)if(n%d===0){ok=false;break;}
 if(ok)P.push(n);
}
const add=(a,h)=>{const b=[h];for(const x of a)b.push(h=Math.abs(h-x));return b};
const first=(a,b)=>a.findIndex((x,k)=>x>=2&&b[k+1]<=1);
const rec=(del)=>{let a=[],p;const out={};for(const q of P){
 if(del.includes(q))continue;
 if(p)a=add(a,(q-p)/2);p=q;out[q]=a;
}return out};
const X=rec([2293,2297]),Y=rec([2297,2309]),a=X[2339],b=Y[2339];
if(a.length!==342||Math.max(...a)!==8||Math.max(...b)!==8||
 a.flatMap((x,k)=>x===b[k]?[]:[[k,x,b[k]]]).join()!=="2,2,6"||
 first(a,X[2341])!==5||first(b,Y[2341])!==2||
 P.find(q=>q>=2339&&X[q].join()===Y[q].join())!==2371)throw Error("prime witness");
for(let m=2;m<=1000;m++){
 const M=2*m+3,u=[M,2,m,m,2+2*m,1],v=[M,2+2*m,m,m,2,1],h=M+2+2*m;
 if(first(u,add(u,h))!==3||first(v,add(v,h))!==1)throw Error("fixed modulus");
}
```
