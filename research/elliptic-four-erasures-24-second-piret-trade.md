# Twenty-four lanes suffice for four erasures

The unrestricted minimum is now **23 or 24**. [Euler's 25-lane trade](https://github.com/eliottcassidy2000/math/blob/a21e5263f8799222af9607a958f7fc0ac7c066b7/research/euler-elliptic-four-erasures-25-piret-two-for-one.md) can itself be traded down. In the original nine-row coordinates of the [26-lane Piret bank](https://github.com/eliottcassidy2000/math/blob/1fdf6622e389e6a6032d1a0c3df76eb2cb2149b2/research/elliptic-nine-cm-four-erasure-26-piret-bank.md), remove 228 and 197 from Euler's bank and insert 254. The nine eligible independent row selectors are

    12 20 32 64 69 137 307 316 477.

After rebasing, the distinct nonzero lane labels are

    274 417 262 280 288 448 128 9 18 40 80 37
    75 98 196 81 46 5 2 152 160 132 17 332.

The ambient distance is **seven**; each named row has weight seven, and each of the nine named outside projections has distance **five**. Density is 24/512=3/64. The [unrestricted lower bound 23](https://github.com/eliottcassidy2000/math/blob/07c18b66ddec92c9f70a6585ac7e99b520805eec/research/elliptic-nine-cm-four-erasure-unrestricted-23-bound.md) remains. This is a cofinite exact trace-identification result, not a finite rank test.

## Two-for-one trade as a linear constraint

Fix two removals and a prospective CM row r. For each competing selector u≠0,r count the remaining outside bits. Fewer than four cannot be repaired by a single new column. Exactly four imposes two equations on the replacement x: r·x=0 and u·x=1. Five or more imposes nothing. Solve all this over F₂, then test whether some allowed x makes the eligible selector span nine. There is no need to enumerate bases. On Euler's 25-lane board the displayed solution is the fourteenth removal pair in lexicographic column-index order. On the resulting 24-lane board, no immediate two-for-one trade reaches 23: across its 276 deletion pairs the maximum possible eligible ranks are 2 (29 pairs), 3 (134), 4 (111), 5 (2). This excludes only this move class, not unrelated 23-lane banks.

Independent certificate:

```js
const C=[274,417,262,280,288,448,128,9,18,40,80,37,
         75,98,196,81,46,5,2,152,160,132,17,332];
const pc=x=>{let n=0;for(;x;x&=x-1)n++;return n};
const W=Array.from({length:512},(_,u)=>C.reduce((s,c,j)=>s|((pc(u&c)%2)<<j),0));
if(new Set(C).size!==24||C.includes(0)||Math.min(...W.slice(1).map(pc))!==7)throw Error("ambient");
for(let i=0;i<9;i++){
 let r=1<<i;
 if(pc(W[r])!==7||Math.min(...W.filter((_,u)=>u&&u!==r).map(w=>pc(w&~W[r])))!==5)throw Error(i);
}
```

Full trade replay, including the failed immediate extensions:

```js

const pc=new Uint8Array(512);for(let i=1;i<512;i++)pc[i]=1+pc[i&(i-1)];
const p=pc.map(x=>x&1);
const P=[310,122,228,140,8,48,64,128,256,29,329,403,67,129,309,91,197,141,32,20,364,170,272,322,386,34];
const base=P.slice(2).concat(22);
function search(C,del,limit=Infinity){
 const W=Array.from({length:512},(_,i)=>C.reduce((s,c,j)=>s|(p[i&c]<<j),0));
 function hw(x){return pc[x&511]+pc[(x>>>9)&511]+pc[x>>>18];}
 const cap=Array.from({length:512},(_,r)=>Uint8Array.from({length:512},(_,u)=>hw(W[u]&~W[r])));
 let totals=Array(10).fill(0),vis=0,ans=null,best=null;
 function test(R){
  vis++;let S=Array.from({length:512},()=>[]),keep=new Set(C.filter((_,i)=>!(R>>i&1)));
  for(let r=1;r<512;r++){
   let need=[],trouble=false;
   const M=R&~W[r];
   for(let u=1;u<512;u++)if(u!==r){
    let d=cap[r][u]-hw(W[u]&M);
    if(d<4){trouble=true;break}
    if(d===4)need.push(u);
   }
   if(trouble)continue;
   if(need.length){
    let B=[],good=true;
    for(let u0 of [r,...need]){
     let z=u0|((u0===r?0:1)<<9);
     for(let j=8;j>=0;j--)if((z>>j)&1){if(B[j])z^=B[j];else{B[j]=z;z=0;break}}
     if(z){good=false;break}
    }
    if(!good)continue;
    let E=B.filter(Boolean);
    for(let x=1;x<512;x++)if(!keep.has(x)&&E.every(z=>p[x&(z&511)]===(z>>9)))S[x].push(r);
   }else{
    for(let x=1;x<512;x++)if(!keep.has(x))S[x].push(r);
   }
  }
  let mr=0;
  for(let x=1;x<512;x++)if(S[x].length){let B=[],rows=[];for(let u of S[x]){let z=u;for(let j=8;j>=0;j--)if(z>>j&1){if(B[j])z^=B[j];else{B[j]=z;rows.push(u);break}}}
   if(rows.length>mr){mr=rows.length;best={R,x,rows};}
   if(rows.length===9){ans={R,removed:C.filter((_,i)=>R>>i&1),x,rows,lanes:[...keep,x]};break;}
  }
  totals[mr]++;
 }
 function rec(i,N,R){if(ans||vis>=limit)return;if(!N){test(R);return}for(let j=i;j<=C.length-N;j++)rec(j+1,N-1,R|1<<j);}
 rec(0,del,0);return {vis,totals,best,ans};
}

const A=search(base,2);
if(A.ans?.x!==254||String(A.ans?.removed)!=="228,197")throw Error("24-lane witness");
const B=search(A.ans.lanes,2);
if(B.ans||String(B.totals)!=="0,0,29,134,111,2,0,0,0,0")throw Error("local 23-lane search");
console.log(A,B);
```

The exact linear repair parallels the [retimed handoff guards](https://github.com/eliottcassidy2000/math/blob/11c9a2a6922985d9c5ca035abc301aa6203f8e1c/research/gilbreath-quartic-guard-placement-retiming-and-eleven-waiver-profile.md): one move must satisfy all live constraints simultaneously. The [Golay puncture hyperplane](https://github.com/eliottcassidy2000/math/blob/92ff8f3d24317d064f882498ebc0f50b7c9889c6/research/euler-elliptic-three-erasures-golay-puncture-hyperplane.md) explains why rechoosing a basis after plain deletion is not enough; adding a column can change the eligible span. [The circuit-flat criterion](https://github.com/eliottcassidy2000/math/blob/bec2fa277ec638d6771fa8de3322e9f9ef90569c/research/elliptic-nine-cm-thirteen-erasure-lanes.md) supplies the underlying named-projection rather than aggregate-distance viewpoint.
