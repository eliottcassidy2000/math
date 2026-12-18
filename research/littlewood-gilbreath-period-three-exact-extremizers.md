# Only two extremizers survive at high caps on the three-site gate

In the three-periodic integer model on gate (1,0,1), [Riemann proved the sharp all-height cooling bound M](./riemann-gilbreath-period-three-all-height-cooling-bound.md). For every M≥6, the only initial triples taking exactly M double steps to become binary are

    (0,M,1) and (M,0,1)

in the fixed phase used there. The [explicit trajectory](./littlewood-gilbreath-period-three-integer-cooling-witness.md) shows both are extremizers, since swapping the first two coordinates commutes with the return.

A simple image restriction gives rigidity. If (u,v,w)=F(a,b,c) in the moving frame, then

    |u−v| ≤ w.

In fact u=||b−1|−|c−1||, v=||a−1|−|c−1||, and the two reverse triangle inequalities give |u−v|≤||b−1|−|a−1||≤|a−b|=w. Thus neither advertised extremizer at height at least two has any predecessor.

Check M=6,7,8 by the finite replay below. For the inductive step at M≥9, if the first step lowers the cap, use the all-height M bound on its image. To match M steps it must lower by exactly one and land at a cap-(M−1) extremizer, which is forbidden by the image inequality. If the first step is a plateau, the [plateau analysis](./riemann-gilbreath-period-three-all-height-cooling-bound.md) says that, up to swapping the first two coordinates, it starts at (0,M,t). Only t=1 is the advertised trajectory. Every other plateau is paid for by a block of length 2 or 3 whose terminal cap falls by at least that length. Matching M then requires the terminal cap to be exactly M minus that length and the terminal to be an extremizer at that cap. Since it is at least six, induction and the same image inequality rule out that outcome. A block that already cools cannot be extremal at M≥9.

This addresses three-periodic height lanes and not arbitrary integer lanes on the same gate. The exact small numbers of extremizers at caps 2,3,4,5 are 6,12,6,6 respectively.

```js
function scan(M){
 const K=M+1,V=new Uint16Array(K**3);const e=[[1,0,1],[1,1,0],[0,1,1]];
 function step([a,b,c],t){const v=[a,b,c], w=e[t];return v.map((x,i)=>{const j=(i+1)%3,y=v[j],d=Math.abs(x-y);return w[j]&&!Math.min(x,y)&&d>=2?d-2:d;});}
 const worth=x=>Math.max(...x)>1;
 function rec(x){if(!worth(x))return 0;let k=(x[0]*K+x[1])*K+x[2];if(V[k])return V[k];let y=x;for(let t=0;t<3;t++){y=step(y,t);if(!worth(y))return V[k]=t+1;}
 if(Math.max(...y)>=Math.max(...x))throw Error('no drop');return V[k]=3+rec(y);}
 let ans=[];for(let m=0;m<=M;m++){let best=0,wit,all=[];for(let a=0;a<=m;a++)for(let b=0;b<=m;b++)for(let c=0;c<=m;c++){if(Math.max(a,b,c)!==m)continue;let v=rec([a,b,c]);if(v>best){best=v;wit=[a,b,c];all=[];}if(v===best)all.push([a,b,c]);}ans.push([m,best,all]);}return ans;}
for(const [m,t,V] of scan(8).slice(2)){
 if(t!==m||V.length!==[6,12,6,6,2,2,2][m-2])throw Error("small count");
 if(m>=6&&JSON.stringify(V)!==JSON.stringify([[0,m,1],[m,0,1]]))throw Error("small rigidity");
}
```
