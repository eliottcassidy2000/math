# Exact cap-class census for the depth-nine prime-admissible maximizers

The [all-cap wheel bounds](https://github.com/eliottcassidy2000/math/blob/46694c62bb7f1daf99e31c61b50b35500f5cfb5a/research/gilbreath-depth-nine-prime-admissible-deficits-two-three-four.md) give optimal normalized scores 6,10,12 at deficits 2,3,4. The full large-cap census is:
```
deficit    score    mod-3 eligible extremal families    cap classes mod 1155 attaining it
   2         6                     2                                 198
   3        10                     1                                 154
   4        12                     4                                 231
```
Families are counted up to reversing the whole base. “Large cap” here means M>140d. All-prime admissibility still does not certify consecutive primes.

## Exhaust the extremal families once, then lift cap classes

The residue-class upper table already excludes all but M≡2,2,1 (mod 3) at deficits 2,3,4 respectively. Use representative caps 281,422,565. By the [sharp site bounds and cap transport](https://github.com/eliottcassidy2000/math/blob/5c1bba15d866a23eae493e542efb17f596efbd1a/research/hadamard-gilbreath-unit-deficit-sharp-depth-seventeen.md), scaled by d, every actual tape at M>140d is obtained from one at the representative in its mod-3 class. Each slot has the form cM+b with c∈{0,1}, and replacing M in that form preserves the entire difference cone, deficit, and endpoint score. It preserves the mod-3 wheel when the residue is fixed.

At the representative, enumerate the marked larger-parent path and loss composition. Keep every inverse history of each side that reaches the target endpoint score and avoids 3 with the specified anchor, then glue the sides at that same anchor. Deduplicate by whole base row. The high path is unique, because its heights stay positive; each pair of parents must therefore be unequal. Reversing the base flips the first marked turn, so restricting that turn to zero gives exactly one representative per reflection class.

Here are all of the bases found at those representatives:
```
d=2:
273,275,278,280,281,281,0,281,2,275
273,275,278,280,281,281,0,280,2,275

d=3:
10,416,3,421,0,422,422,421,417,412

d=4:
553,6,562,0,565,0,1,2,6,16
553,6,562,0,565,0,1,0,4,14
12,559,3,565,0,565,564,565,561,551
12,559,3,565,0,565,564,563,559,549
```
Each listed row represents the affine family obtained by varying the cap in slots above half the representative cap.

For each family check the eleven partial prime-position offsets mod 3,5,7,11. The mod-2 translate can be odd and every prime greater than 11 automatically misses a residue. All these families pass 11 in every cap class. At deficit 2 the second family's cap set is contained in the first's; of the 198 total classes, 132 have just one family and 66 have two. At deficit 3 all 154 classes have just one. At deficit 4 the four families contribute 88,66,77,132 classes before taking their union. The multiplicity census is 132 with one family, 66 with two, 33 with three, and none with four. Thus a single witness at deficit 4 only finds 88 of the 231 attainable classes.

## Integer replay

```js
function templates(n,M,d,K){
 let W=Array(n).fill(0), L=Array(n+1).fill(0),R=L.slice(),trees=[0,1].map(()=>Array.from({length:n+1},()=>Array(n)));
 let A=new Map,plans=0;
 function sides(s,anchor){
  const rows=trees[s],out=[];
  function step(k,len){if(k===n){let g=M-L[n],q=len?rows[k][len-1]:g;if(Math.min(q,M-q)<K)return;
    let a=(anchor+(s?2*(g+1):0))%3;if(!a)return;for(let j=0;j<len;j++){a=(a+(s?2:1)*(rows[k][j]+1))%3;if(!a)return;}
    out.push(rows[k].slice(0,len));return;}
   const grow=+(W[k]!==s),old=rows[k],next=rows[k+1],p=grow?L[k]:M-R[k+1];if(grow)next[0]=p;
   go(0,p);function go(j,y){if(j===len){step(k+1,len+grow);return;}
    const v=old[j];if(y+v<=M){next[j+grow]=y+v;go(j+1,y+v);}if(v&&y-v>=0){next[j+grow]=y-v;go(j+1,y-v);}}
  }
  step(0,0);return out;
 }
 for(let w=0;w<1<<(n-1);w++){
  let z=0;for(let i=1;i<n;i++)z+=(W[i]=w>>(i-1)&1);
  if(!z)continue;let side=2*z<=n?0:1;each(0,d);
  function each(k,r){R[k]=r;if(k<n){for(let j=0;j<=r;j++){L[k]=j;each(k+1,r-j)}return;}L[n]=r;plans++;
   for(let a=1;a<=2;a++){let s=sides(side,a);if(!s.length)continue;let t=sides(1-side,a);for(let u of s)for(let v of t){let x=(side===0?u:v).slice().reverse().concat(M-r,side===0?v:u);A.set(x.join(),x);}}
  }
 }
 return [...A.values()];
}
function census(M,d,K){
 let forms=templates(9,M,d,K), masks=new Set, count=[];
 for(let a of forms){
   let q=a.map(x=>x>M/2?[1,x-M]:[0,x]);
   let rs=[];for(let m=0;m<1155;m++){let z=[0];for(let [s,t]of q)z.push(z.at(-1)+2*(s*m+t+1));
      if([3,5,7,11].every(p=>Array.from({length:p},(_,r)=>r).some(r=>z.every(t=>(r+t)%p!==0)))){masks.add(m);rs.push(m);}
   }count.push(rs.length);
 }
 return [d,M,K,forms.length,masks.size, count.reduce((a,b)=>a+b,0),[...masks].sort((a,b)=>a-b),forms];
}
for (const [M,d,K,L,U,S] of [[281,2,6,2,198,264],[422,3,10,1,154,154],[565,4,12,4,231,363]]) {
  const row=census(M,d,K);
  if (row[3]!==L || row[4]!==U || row[5]!==S) throw Error(JSON.stringify(row.slice(0,6)));
  console.log(row.slice(0,6));
}
```

Archive transfers: the [symbolic-cap census](https://github.com/eliottcassidy2000/math/blob/75cd04b2fae5af88499486ac57f24754e75dcd6c/research/gilbreath-depth-nine-small-deficits-affine-cap-census.md) preserves the parameter on both flanks; the [depth-nine wheel law](https://github.com/eliottcassidy2000/math/blob/2b35ba9f1c726a1dd890d1dd51a6be4450830f82/research/euler-gilbreath-depth-nine-deficit-two-mod-three.md) supplies the sharp deficit-two branch; the [rooted comparison atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) distinguishes distinct affine witnesses from cap classes covered by their union.
