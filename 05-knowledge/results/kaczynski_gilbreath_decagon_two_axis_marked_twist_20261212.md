# The two-axis decagon seam has an invisible marked twist

Start with [Euler's punctured decagon port](https://app.slack.com/archives/C0CR5PHT4LR/p1797075460580099) and his [nine-fill seam gluing](https://app.slack.com/archives/C0CR5PHT4LR/p1797075568016069). There are **two** identifications of the shared two-axis grid with the same unmarked behavior: eighteen triangles, nine minimum fills, of which four use no triangle in the common grid. Each of the two designated private entrance triangles occurs in three minima in both identifications. Yet the joint count depends on the twist:

    two entrances, ordered (absent,present) on each side

              all minima          seam triangles barred
    straight   [3 3; 3 0]                [0 2; 2 0]
    twisted    [4 2; 2 1]                [1 1; 1 1]

So in the straight case the marks exclude each other; in the twisted case they are independent, including when the seam is barred. In the twisted case the conjunction selects **one** minimum fill. This is an exact two-mark transfer, not a renewed one-mark recursion.

## Local register and direct count

Use the decagon

    0000 0111 1002 1021 1211 2001 2012 2102 2110 2222.

Delete 1002 and 2102. The shared chart fixes suffix 02 and varies the first two coordinates. Keep the private triangle through 2001 in direction 3 as the entrance read. When counting arm triangles, do not count any triangle lying entirely in the shared chart; those are counted separately when gluing. For a surviving shared-chart mask, record how many arm completions omit or contain the entrance. The exact rows through two extra triangles are:

| Cost | Offers in the shared chart | Entrance absent | Entrance present |
|---:|---|---:|---:|
|8|0002, 2202|1|0|
|9|1002, 2002, 2202|0|1|
|9|0002, 2002, 2102|1|0|
|10|1002, 2102|0|1|
|10|0002, 2202|8|0|

There are no other rows at these lengths. To check this, a triangle can contain at most one of the eight exterior boundary flags, and each such flag requires odd incidence. Costs eight and nine therefore require one triangle per exterior flag, plus respectively zero and one internal triangle. Cost ten allows either two internal triangles or one flag with three triangles. Retain the exact XOR mask once all exterior demands cancel. The replay checks these two cases using an internal-pair XOR bucket.

Let x,y be the shared coordinates. Identify the other arm's private factors with fresh axes. The straight map sends `(x,y) -> (u[x],v[y])` with u=(1,0,2), v=(0,2,1). The twisted map sends `(x,y) -> (u[y],v[x])` with u=(2,0,1), v=(1,2,0). Both send the right short two-point offer on 00,22 to the opposite state on 10,21. They preserve the shared tensor sum. Cross-arm exterior boundary pairs differ in two private coordinates, since each has a deviation in its own private chart. The glued sixteen flags are therefore chordless. The [boundary-plus-two locality rule](https://app.slack.com/archives/C0CR5PHT4LR/p1797075532935469) (with the [identical-support case](https://app.slack.com/archives/C0CR5PHT4LR/p1797075584736939)) ensures every minimum through eighteen stays in the two arms and their shared chart.

The two short masks disagree by two shared-grid lines, L1 and L2; no sixteen-triangle fill can repair that, and parity excludes seventeen. At eighteen each line can be supplied by the left arm, by the right arm, or by the common grid. Each choice has multiplicity one, with the entrance mark recording whether its arm supplied a particular line. In the straight map both marks read the same line, and it cannot be supplied twice. In the twisted map they read different lines, independently. The tables follow immediately. The eight redundant cost-ten completions that leave a short offer do not join any cost-eight offer of the other arm in either map.

Over all twelve shared-grid identifications preserving the common tensor value (including factor interchange), the pairs (minimum cost, number) are (16,1) four times, (18,1) twice, (18,4) four times, and (18,9) twice. A grid identification is a triangle-geometry relabeling, not a change of the minimum-fill algorithm.

## Replay

The first function certifies the local marked table. The second sums the independent arm tables joined to up to two shared-grid lines and reads each entrance separately.

```js
const J=(()=>{

const Q=["0000","0111","1002","1021","1211","2001","2012","2102","2110","2222"];
const P=Q.filter(x=>!["1002","2102"].includes(x)),seam=Array.from({length:9},(_,i)=>i.toString(3).padStart(2,"0")+"02");
const bt=x=>1n<<BigInt(parseInt(x,3));
const tri=(q,a)=>[0,1,2].reduce((s,j)=>s|bt(q.slice(0,a)+j+q.slice(a+1)),0n);
const W=P.reduce((s,q)=>s|bt(q),0n),V=seam.reduce((s,q)=>s|bt(q),0n);

const all=[];
for(let i=0;i<81;i++){let q=i.toString(3).padStart(4,"0");for(let a=0;a<4;a++)if(q[a]==="0")all.push(tri(q,a));}
const L=tri("2001",3),U=all.filter(x=>!(x&W)&&(x&V)!==x),M=[{},{},{}],i0=P.indexOf("2001");
function put(B,s,k){
 let z=s^W;if((z&V)!==z)return;let key=seam.filter(q=>z&bt(q)).join(",");
 let a=B[key]??=[0,0];a[k]++;
}
const A=P.map(q=>Array.from({length:4},(_,j)=>tri(q,j)));
function marks(i,s,h,fn,C=A,odd=-1){if(i===P.length){fn(s,h);return;}
 for(let line of C[i]){let v=i===i0?(i===odd? +(line!== (A[i].reduce((s,t)=>s^t,0n)^L)) : +(line===L)):h;marks(i+1,s^line,v,fn,C,odd);}}
let U1=new Map();for(let v of U){let w=v&~V;(U1.get(w)??(U1.set(w,[]),U1.get(w))).push(v);}let U2=new Map();for(let j=0;j<U.length;j++)for(let i=0;i<j;i++){let q=U[i]^U[j],v=q&~V;(U2.get(v)??(U2.set(v,[]),U2.get(v))).push(q);}
marks(0,0n,0,(s,h)=>{
 put(M[0],s,h);let z=(s^W)&~V;
 for(let v of U1.get(z)??[])put(M[1],s^v,h);for(let v of U2.get(z)??[])put(M[2],s^v,h);
});
for(let i=0;i<P.length;i++){let C=A.slice(),b=A[i].reduce((s,t)=>s^t,0n);C[i]=A[i].map(x=>x^b);marks(0,0n,0,(s,h)=>put(M[2],s,h),C,i);}
return M;

})();
const out=(()=>{

const jets=J;
const ix=x=>parseInt(x.slice(0,2),3);
const W=(1<<0)|(1<<8),b=K=>K.split(",").reduce((a,x)=>a|1<<ix(x),0);
const Q=jets.map(row=>Object.entries(row).map(([k,v])=>[b(k),v]));
const lines=[];for(let i=0;i<3;i++){lines.push([0,1,2].reduce((a,j)=>a|1<<(3*i+j),0));lines.push([0,1,2].reduce((a,j)=>a|1<<(3*j+i),0));}
const E=[[0],lines,lines.flatMap((x,i)=>lines.slice(i+1).map(y=>x^y))];
function p(L){return L.length?L.flatMap(x=>p(L.filter(y=>y!==x)).map(y=>[x,...y])):[[]];}
const pp=p([0,1,2]),T=x=>[1,2,3][x],val=i=>((T(i%3)&1)?T(i/3|0):0)|((T(i%3)&2)?T(i/3|0)<<2:0);
const tensor=m=>Array.from({length:9},(_,i)=>i).reduce((a,i)=>a^((m>>i&1)?val(i):0),0);
const out=[];
for(let swap=0;swap<2;swap++)for(let u of pp)for(let v of pp){
 const f=i=>{let x=i/3|0,y=i%3;return 3*u[swap?y:x]+v[swap?x:y];};
 const g=m=>Array.from({length:9},(_,i)=>i).reduce((a,i)=>a|((m>>i&1)<<f(i)),0);
 if(tensor(g(W))!==tensor(W))continue;
 let G=[];
 for(let t=0;t<3;t++){let H=[[0,0],[0,0]],D=[0,0,0],Z=[[0,0],[0,0]];let list=[];for(let l=0;l<=t;l++)for(let r=0;r<=t-l;r++)for(let [a,e]of Q[l])for(let [b,f]of Q[r])for(let m of E[t-l-r])if((a^g(b)^m)===0){
 for(let i=0;i<2;i++)for(let j=0;j<2;j++){H[i][j]+=e[i]*f[j]; if(t-l-r===0)Z[i][j]+=e[i]*f[j];}D[t-l-r]+=e.reduce((a,b)=>a+b)*f.reduce((a,b)=>a+b);list.push([l,r,m]);}
 G.push({t,H,Z,D,list});
 if(D.some(Boolean))break;
 }
 out.push({swap,u,v,root:g(W),G:G.at(-1)});
}
return out;

})();
console.log({J,out});
```
