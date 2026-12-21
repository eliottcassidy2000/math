# Actual consecutive-prime four-parent fibre with sharp noisy reads

The [four-parent reverse-read theorem](https://github.com/eliottcassidy2000/math/blob/0132a0d460599d599031feff5d32ccb9cf3e1f3c/research/euclid-gilbreath-ternary-parent-all-noisy-read-budgets.md) now has a literal consecutive-prime example for one wrong report. These four eight-prime windows all start at 3 modulo 4. They share **the same raw affine parameters M=3, c=2**, and the same five-cell depth-three half-gap word **(2,2,0,2,0)**. The four different six-cell depth-two rows exhaust its ternary parents in that model.

| First prime | Seven actual half-gaps | Depth-two parent, divided by 2 |
|---:|---|---|
| 239 | 1, 5, 3, 3, 3, 1, 3 | 210011 |
| 19,447 | 5, 3, 3, 1, 3, 3, 3 | 101100 |
| 183,283 | 3, 5, 1, 3, 5, 1, 5 | 121122 |
| 879,667 | 3, 3, 5, 1, 5, 3, 1 | 012211 |

The prefix XOR labels of (1,1,0,1,0) are (0,1,0,0,1,1), so each of the two disjoint-pair read types has exactly three cells. With one wrong ternary report, **four adaptive reads** recover the complete integer parent, and **six fixed reads** are necessary. These are not readouts modulo two. The four actual witnesses are enough for the lower bound, and the two-shore assumption specifies the upper-bound model. Supplying more metadata, such as the exact root, may distinguish the candidates and is not part of this read model.

The half-gap cap five is sharp for realizing this fibre *in the two-shore affine model*: a parent with an entry four at depth two requires consecutive half-gaps M-2 and M+2. Positivity makes M at least three, so one gap is at least five. Every displayed witness attains the cap. This complements [Shannon's actual ternary-language census](https://github.com/eliottcassidy2000/math/blob/07a04b4becdac2ac13621e52c39e686ed5420fae/research/shannon-gilbreath-actual-full-31-ternary-carrier-words.md) by keeping one common child, common carrier parameters, and enough physical copies for a noisy inverse.

## Exact replay

```js
const A=[{"p":239,"a":[239,241,251,257,263,269,271,277],"row1":[1,5,3,3,3,1,3],"row2":[4,2,0,0,2,2],"row3":[2,2,0,2,0],"list":[[3,"10111100"]]},{"p":19447,"a":[19447,19457,19463,19469,19471,19477,19483,19489],"row1":[5,3,3,1,3,3,3],"row2":[2,0,2,2,0,0],"row3":[2,2,0,2,0],"list":[[3,"01110000"]]},{"p":183283,"a":[183283,183289,183299,183301,183307,183317,183319,183329],"row1":[3,5,1,3,5,1,5],"row2":[2,4,2,2,4,4],"row3":[2,2,0,2,0],"list":[[3,"00100101"]]},{"p":879667,"a":[879667,879673,879679,879689,879691,879701,879707,879709],"row1":[3,3,5,1,5,3,1],"row2":[0,2,4,4,2,2],"row3":[2,2,0,2,0],"list":[[3,"00010110"]]}];
function prime(x){if(x<2)return false;for(let p=2;p*p<=x;p++)if(x%p===0)return false;return true;}
const fold=a=>a.slice(1).map((x,j)=>Math.abs(x-a[j]));
for(const r of A){
 const a=[];
 for(let x=r.p;a.length<8;x++)if(prime(x))a.push(x);
 const g=a.slice(1).map((x,j)=>(x-a[j])/2), y=fold(g), z=fold(y);
 if(r.p%4!==3||a.join()!==r.a.join()||g.join()!==r.row1.join()||
    y.join()!==r.row2.join()||z.join()!=="2,2,0,2,0")throw Error("prime replay");
 const [M,b]=r.list[0];
 if(M!==3||g.some((x,i)=>x!==M+2*(Number(b[i+1])-Number(b[i]))))throw Error("carrier");
}
let d=6;
for(let i=0;i<4;i++)for(let j=i+1;j<4;j++)d=Math.min(d,A[i].row2.filter((x,k)=>x!==A[j].row2[k]).length);
if(d!==3)throw Error("distance");
```

The prime occurrence here is unconditional. No infinite bulk universality, arbitrary-fault prime family, or leading-wall claim follows from the four windows.
