# One wrong comparison can defeat all second bits at width seven

Allow one arbitrary wrong ternary comparison (less, equal, greater) among the 21 adjacent comparisons of a seven-half-gap triangle, with all top parities still trusted. Knowing every second bit is equivalent to knowing every cell modulo four. Two candidates remain indistinguishable under this budget if they have the same mod-four cells and comparison logs at Hamming distance at most two: choose a common report by splitting the mismatches between the two candidates.

## Actual cap-12 obstruction

The following two blocks consist of consecutive primes:
```
start 36887: 6 1 6 3 2 3 1   first positive hot depth 1
start 267643: 2 1 6 3 2 3 1   first positive hot depth 2
```
Their entire mod-four triangles agree. The only sign differences are at zero-based (row,column) (1,0) and (2,0). At (1,0), the first word has a tie and the second has a rise. At (2,0), the first has a rise and the second a fall. Report the tie and the fall; that incurs one wrong comparison whichever word generated the data. Thus **all 28 second bits fail** on this pair. One reliable 4's bit at the first top cell distinguishes the pair.

Under the usual restriction of at most two ordinary gaps above 8, the complete width-seven wheel census gives the following counts of unordered unlike-first-hit pairs with equal mod-four triangles, by their true sign distance:
```
ordinary cap     distance 0    distance 1    distance 2
10                    0             0             0
12                    0             0             8
14                    0             0            36
16                    0             1            39
18                   18            25           121
```
The cap is therefore sharp: ordinary cap 10 is safe with the full second-bit plane, but cap 12 fails on actual primes. At cap 14 all 36 confusable pairs use both a tie/non-tie difference and a rise/fall difference. If ties are independently trusted and errors can *only* reverse a strict comparison, the full second-bit plane still determines the label at cap 14. Also no one of these 36 pairs shares its total span, so a reliable exact span rules all of them out at that cap.

## Exact span plus ends can fail at cap 18

Actual starts 7,363,163 and 8,107,103 give half-gaps (4,3,3,9,3,5,1) and (4,3,3,5,3,9,1). Both have the same outer gaps and span 56, and every cell agrees mod four. Their comparison logs are two strict reversals apart, and the first positive hot labels are depth 3 and never. Thus at cap 18 even knowing the ends, exact span and tie positions does not repair one arbitrarily wrong strict sign. At cap 16 the wheel census excludes any such alias with both endpoint and span pins. This is a local observability result, not a statement about the anchored prime-2 wall.

```js
function transcript(w){
 let a=w, signs="", mod4="", first=0;
 for(let t=0;a.length;t++){
   mod4+=a.map(x=>x%4).join("");
   if(t && !first && a[0]>1)first=t;
   const d=a.slice(1).map((x,i)=>x-a[i]);
   signs+=d.map(x=>Math.sign(x)+1).join("");
   a=d.map(Math.abs);
 }
 return {signs,mod4,first};
}
function scan(C){
 const groups=new Map(), w=[], B=[0];
 function go(k){
  if(w.length===7){
   const a=transcript(w), x={...a,w:w.slice(),span:B.at(-1)};
   if(!groups.has(a.mod4))groups.set(a.mod4,[]);
   groups.get(a.mod4).push(x);return;
  }
  for(let x=1;x<=C;x++){
   if(k+(x>4)>2)continue;
   B.push(B.at(-1)+2*x);
   if([3,5,7].every(p=>new Set(B.map(b=>b%p)).size<p)){
    w.push(x);go(k+(x>4));w.pop();
   }
   B.pop();
  }
 }
 go(0);
 const h=[0,0,0],check={span:0,pins:0,pure:0};
 for(const X of groups.values())
 for(let i=0;i<X.length;i++)for(let j=0;j<i;j++){
   const a=X[i],b=X[j];if(a.first===b.first)continue;
   let d=0,tie=0;
   for(let s=0;s<a.signs.length;s++)if(a.signs[s]!==b.signs[s]){
    d++;if(a.signs[s]==="1"||b.signs[s]==="1")tie++;
   }
   if(d>2)continue;
   h[d]++;if(!tie)check.pure++;
   if(a.span===b.span){
    check.span++;
    if(a.w[0]===b.w[0]&&a.w[6]===b.w[6])check.pins++;
   }
 }
 return [h,check];
}
const expect=[[0,0,0],[0,0,8],[0,0,36],[0,1,39],[18,25,121]];
for(let c=5;c<=9;c++){
 const [h,k]=scan(c);if(h.join()!==expect[c-5].join())throw Error("counts");
 if(c===7&&(k.span||k.pure))throw Error("cap fourteen");
 if(c===8&&k.pins)throw Error("cap sixteen");
 if(c===9&&k.pins!==6)throw Error("cap eighteen");
}
function prime(n){for(let d=2;d*d<=n;d++)if(n%d===0)return false;return n>=2;}
for(const [p,w] of [[36887,[6,1,6,3,2,3,1]],[267643,[2,1,6,3,2,3,1]],
                    [7363163,[4,3,3,9,3,5,1]],[8107103,[4,3,3,5,3,9,1]]]){
 const B=[0];for(let x of w)B.push(B.at(-1)+2*x);
 for(let i=0;i<=B.at(-1);i++)if(prime(p+i)!==B.includes(i))throw Error("prime interval");
}
```
