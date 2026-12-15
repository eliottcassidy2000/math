# Swapping two feeds changes a real prime-panel exit

[The exit toll](https://github.com/eliottcassidy2000/math/blob/a4ef6b8946c03052c406d3cf296da2efbc10b45f/research/gilbreath_real_zero_panel_exit_exact_toll_20261215.md) describes the right edge of an even half-gap panel followed by odd M: the edge height follows H↦|H−C|, in the order of right-edge panel feeds C. First loss depends on crossing M by a partial sum. The following test goes beyond matching raw residues: even the **complete unordered multisets** of the actual integer inputs and of all feeds can agree while the exit outcomes differ.

## Adjacent swap law

For nonnegative height x and feeds 0≤a≤b, let F_(a,b)(x)=||x−a|−b|. The exact difference of the two orders is
```
F_(a,b)(x) − F_(b,a)(x)
 = 2 max(0, min(x,a,b−x,b−a)).
```
For x≥b both expressions are |x−a−b|. For 0≤x≤a the difference is 2 min(x,b−a). For a≤x≤b it is 2 min(a,b−x). Thus distinct positive feeds differ in their two-step result exactly when 0<x<b. Order is invisible above both feeds, but not below the larger one. A common later feed C erases a current difference u≠v exactly at the midpoint 2C=u+v; all subsequent feeds then agree. These statements concern numeric heights, not a formal survival of an orientation coefficient after a fold.

## Same residues, input multiset, exit and feed multiset on actual primes

Take complete preceding even panels at the two actual prime starts below. The last input is the first odd half-gap following each panel.

| Start | Input panel followed by exit | Ordered feeds | Right-edge heights |
|---|---|---|---|
| 656459 | 6,4,2,18,4 ; 17 | 4,14,2,12,2 | 17,13,1,1,11,9 |
| 10833311 | 6,4,18,2,4 ; 17 | 4,2,14,12,2 | 17,13,11,3,9,7 |

The two complete input words agree coordinatewise mod 16, and differ by just one adjacent transposition of panel entries. The odd exits are identical. The ordered feed words likewise differ only by swapping the adjacent feeds 14 and 2. The first loss is at fold two vs fold three, and the terminal heights are 9 vs 7. At the shared pre-swap height 13 the swap law gives a two-unit gap. The common tail reflects it at feed 12, then preserves it at feed 2. This is a finite, actual-prime obstruction to using unordered feed information, not a counterexample to the wall from prime 2.

## Replay

```js
const N=11000000,S=new Uint8Array(N+1);
for(let p=3;p*p<=N;p+=2)if(!S[p])for(let j=p*p;j<=N;j+=2*p)S[j]=1;
const want=[656459,10833311];
const fixture=want.map(start=>{
 const p=[];for(let x=start-2;p.length<8;x+=2)if(!S[x])p.push(x);
 const i=p.indexOf(start);
 // Find the actual preceding prime too, to prove maximality on the left.
 let prev=start-2;while(S[prev])prev-=2;
 if(!((start-prev)/2%2))throw Error("left boundary");
 const g=p.slice(i,i+7).slice(1).map((x,j)=>(x-p[i+j])/2);
 if(g.length!==6||g.slice(0,5).some(x=>x%2)||!(g[5]%2))throw Error("panel");
 const C=[],w=g.slice(0,-1),H=[g[5]];
 while(w.length){C.push(w.at(-1));H.push(Math.abs(H.at(-1)-C.at(-1)));
  for(let j=0;j+1<w.length;j++)w[j]=Math.abs(w[j+1]-w[j]);w.pop();}
 return [g,C,H];
});
const expected=[
 [[6,4,2,18,4,17],[4,14,2,12,2],[17,13,1,1,11,9]],
 [[6,4,18,2,4,17],[4,2,14,12,2],[17,13,11,3,9,7]]
];
if(JSON.stringify(fixture)!==JSON.stringify(expected))throw Error(fixture);
```
