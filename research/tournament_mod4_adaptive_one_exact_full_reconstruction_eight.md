# Eight adaptive seam reads recover the full tournament, even counting the exact upgrade

On five labels, already [eight adaptive mod-four reads](https://github.com/eliottcassidy2000/math/commit/3df54d02cf492a061cbb341c8336042c172dfa54) suffice for the 1,008 full-report classes, and [nine fixed](https://github.com/eliottcassidy2000/math/blob/a9100f0675aa7b7742fcbe5b1ba5ee3334df788f/research/tournament_mod4_five_label_exact_nine_seam_banks_20261215.md) are necessary for those classes. The remaining ambiguity may sound like an obligatory ninth adaptive read for full reconstruction. It is not: **exactly eight adaptive reads suffice for the labeled tournament, with at most one exact sum.** The exact sum need only occur when just one true cut/converse pair remains. Seven cannot work even when the exact read is allowed earlier.

Each node carries the surviving labeled 10-bit words, unused mod-four coordinates, permission for one exact read, and remaining depth. Partition the candidates by the chosen query's four residue values or five exact values and recurse on all nonempty branches. In the restricted upper-bound recursion, the exact option is offered only to two words agreeing under all fifteen mod-four reports. An exact read may upgrade a queried residue. The unrestricted lower-bound search even allows that upgrade anywhere. Constant queries never help; a remaining depth d with one exact allowance can distinguish at most 5·4^(d−1) outcomes (or 4^d without it). The recursion is exact by induction.

The unrestricted depth-seven run returned false with 45,707 nonterminal states considered. The collision-only depth-eight run returned true with 689. Thus the benefit comes from ending ambiguous branches with the exact read sooner, not from granting an additional slot or replacing six reads by exact values as in the fixed mixed-precision model. This is a clean-answer finite reconstruction result, not a fault budget.

```js
function test(depth){const E=[];for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)E.push([i,j]);const S=[];for(let i=0;i<10;i++)for(let j=i+1;j<10;j++){let U=E[i],V=E[j];if(!U.some(x=>V.includes(x)))S.push(E.map(([a,b],k)=>((U.includes(a)&&V.includes(b))||(U.includes(b)&&V.includes(a)))?k:-1).filter(v=>v>=0));}
const A=[];for(let x=0;x<1024;x++){const q=S.map(r=>r.reduce((s,j)=>s+(x>>j&1),0));A.push(q);}

const memo=new Map();let nodes=0;
function F(C,R,ex,d){if(C.length<=1)return true;if(d===0||C.length>4**d*(ex?1.25:1))return false;
const key=R+"/"+ex+"/"+d+"/"+C.join(",");
if(memo.has(key))return memo.get(key);nodes++;const opts=[];
for(let j=0;j<15;j++)for(let kind=0;kind<2;kind++){
 if(kind?!ex:!(R>>j&1))continue;const B=[[],[],[],[],[]];for(const x of C)B[kind?A[x][j]:A[x][j]%4].push(x);
 const n=B.filter(z=>z.length>0).length;if(n<2)continue;
 B.sort((a,b)=>b.length-a.length);opts.push([B[0].length,j,kind,B]);
}
opts.sort((a,b)=>a[0]-b[0]);for(const [_,j,kind,B] of opts){const R1=R&~(1<<j);if(B.every(z=>F(z,R1,ex&&!kind,d-1))){memo.set(key,true);return true}}
memo.set(key,false);return false;
}return [F(A.map((_,i)=>i),32767,true,depth),nodes];
}
const collisionOnly = function collision(depth){const E=[];for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)E.push([i,j]);const S=[];for(let i=0;i<10;i++)for(let j=i+1;j<10;j++){let U=E[i],V=E[j];if(!U.some(x=>V.includes(x)))S.push(E.map(([a,b],k)=>((U.includes(a)&&V.includes(b))||(U.includes(b)&&V.includes(a)))?k:-1).filter(v=>v>=0));}
const A=[];for(let x=0;x<1024;x++){const q=S.map(r=>r.reduce((s,j)=>s+(x>>j&1),0));A.push(q);}

const memo=new Map();let nodes=0;
function F(C,R,ex,d){if(C.length<=1)return true;if(d===0||C.length>4**d*(ex?1.25:1))return false;
const key=R+"/"+ex+"/"+d+"/"+C.join(",");
if(memo.has(key))return memo.get(key);nodes++;const opts=[];
for(let j=0;j<15;j++)for(let kind=0;kind<2;kind++){
 if(kind?!ex:!(R>>j&1))continue;const B=[[],[],[],[],[]];for(const x of C)B[kind?A[x][j]:A[x][j]%4].push(x);
 const n=B.filter(z=>z.length>0).length;if(n<2||kind&&(C.length!==2||A[C[0]].some((v,i)=>(v-A[C[1]][i])%4!==0)))continue;
 B.sort((a,b)=>b.length-a.length);opts.push([B[0].length,j,kind,B]);
}
opts.sort((a,b)=>a[0]-b[0]);for(const [_,j,kind,B] of opts){const R1=R&~(1<<j);if(B.every(z=>F(z,R1,ex&&!kind,d-1))){memo.set(key,true);return true}}
memo.set(key,false);return false;
}return [F(A.map((_,i)=>i),32767,true,depth),nodes];
};
console.log(test(7), collisionOnly(8));
```
