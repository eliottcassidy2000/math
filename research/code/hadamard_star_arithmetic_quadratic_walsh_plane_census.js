{ // arithmetic deck-root monic model, reproducible branch classes

const pop=x=>{let s=0;while(x){x&=x-1;s++}return s};let blocks=[];
function diff(i,j){if(i===j)throw Error();if(i===0)return 1^diff(j,i);if(j===0)return i===4?3:0;if(i>j)return 1^diff(j,i);if(j===4)return 4;return i===1?(j===2?12:20):36}
for(let mask=1;mask<16;mask++){let I=[1,2,3,4].filter((_,i)=>mask>>i&1);for(let deck=0;deck<2;deck++){
 let raw=deck?[0,...I]:I.slice();if(raw.length<3)continue;let roots=raw.slice(),omit=-1,rd;
 if(roots.length%2===0){omit=roots.pop();rd=(i,j)=>diff(roots[j],roots[i])^diff(omit,roots.find((_,k)=>k!==i&&k!==j));}else rd=(i,j)=>diff(roots[i],roots[j]);
 let n=roots.length,d=n-1,B=Array.from({length:d},(_,i)=>Array.from({length:d},(_,j)=>i===j?Array.from({length:n},(_,k)=>k===i?0:rd(i,k)).reduce((a,b)=>a^b,0):rd(j,i)));
 let M=B.map((r,i)=>r.map((_,j)=>B.reduce((a,row,k)=>k===i?a:a^row[j],0)));blocks.push({mask,deck,d,M,raw,roots,omit});
}}
function get(m,d){return blocks.findIndex(b=>b.mask===m&&b.deck===d)}
function v(m,d,x){return BigInt(x)<<BigInt(4*get(m,d))}
function rank(B){let piv=new Map;for(let x of B){while(x){let k=x.toString(2).length;if(!piv.has(k)){piv.set(k,x);break}x^=piv.get(k)}}return piv.size}
function pairing(x,y){let out=0;for(let i=0;i<blocks.length;i++){let a=Number(x>>BigInt(i*4)&15n),b=Number(y>>BigInt(i*4)&15n);out^=(pop(a)*pop(b)+pop(a&b))%2;}return out}
function action(x,k){let y=0n;for(let i=0;i<blocks.length;i++){let z=Number(x>>BigInt(i*4)&15n),b=blocks[i];let w=b.M.reduce((s,row,ii)=>s|((row.reduce((a,v,j)=>a^((z>>j&1)*(v>>k&1)),0))<<ii),0);y|=BigInt(w)<<BigInt(i*4);}return y}
function classP(b,j){if(j===b.omit)return 0;let k=b.roots.indexOf(j);if(k<0)throw Error("not root");return k===b.d?(1<<b.d)-1:1<<k}
let S=[];for(let i=0;i<5;i++)for(let j=i+1;j<5;j++){let z=0n;for(let b of blocks)if(b.raw.includes(i)&&b.raw.includes(j))z^=v(b.mask,b.deck,classP(b,i)^classP(b,j));S.push(z);}
if(rank(S)!==9)throw Error("top");
let fixed=[v(3,1,1),v(5,1,1),v(6,1,1),v(7,0,1)^v(7,1,3),v(7,0,2)^v(7,1,2),v(15,0,1)^v(15,1,12),v(15,0,2)^v(15,1,10)];
let mult=[[v(9,1,1),v(9,1,2)],[v(10,1,1),v(10,1,2)],[v(12,1,1),v(12,1,2)],[v(15,1,1),v(15,1,14)]],planes=[];
for(let m of [11,13,14])planes.push([v(m,0,3),v(m,0,1)],[v(m,1,1),v(m,1,2)]);
function lift(B,x){let z=0n;for(let i=0;i<B.length;i++)if(x>>i&1)z^=B[i];return z}
function basis6(B){let P=new Map;for(let x of B){while(x){let k=31-Math.clz32(x);if(!P.has(k)){P.set(k,x);break}x^=P.get(k)}}return [...P.values()]}
let counts={},table=[],twistCounts={};const twistAssignments=[[0,0,0,1],[0,0,1,2],[0,1,0,2],[1,0,0,2],[1,2,4,8]];
for(let part of [[[0,1],[2,3]],[[0,2],[1,3]],[[0,3],[1,2]]])for(let w of [0,3,5,6]){
 let L=fixed.slice();for(let [i,j] of part)for(let k=0;k<2;k++)L.push(mult[i][k]^mult[j][k]);
 let W=0;for(let i=0;i<3;i++)if(w>>i&1)W|=3<<(2*i);
 let vert=[];for(let x=1;x<64;x++)if(pop(x&W)%2===0)vert.push(x);
 for(let a of basis6(vert))L.push(lift(planes.map(p=>p[0]),a));if(W)L.push(lift(planes.map(p=>p[1]),W));
 if(rank(L)!==17)throw Error("rank");for(let x of L){for(let y of L)if(pairing(x,y))throw Error("iso");for(let k=0;k<6;k++)if(rank(L.concat([action(x,k)]))!==17)throw Error("inv");}
 let a=26-rank(L.concat(S));for(let T of twistAssignments){let good=true;for(let k=0;k<4;k++){for(let x of L){let y=0n;for(let i=0;i<blocks.length;i++){let z=0;for(let j=0;j<4;j++)if(blocks[i].mask>>j&1)z^=T[j];if(z>>k&1)y|=(x>>BigInt(4*i)&15n)<<BigInt(4*i);}if(rank(L.concat(y))!==17){good=false;break}}if(!good)break;}if(good){let key=T.join(',');if(!twistCounts[key])twistCounts[key]={};twistCounts[key][a]=(twistCounts[key][a]||0)+1;}}counts[a]=(counts[a]||0)+1;table.push({part,w,a});
}
function lag(d){let x=1n;for(let i=1;i<=d;i++)x*=1n+(1n<<BigInt(i));return x}
let second=0n;for(let a in counts)second+=BigInt(counts[a])*lag(8+Number(a));
console.log({counts,twistCounts,table,second:String(second)});

function ker(cols){let P=new Map(),K=[];for(let i=0;i<cols.length;i++){let x=cols[i],z=1n<<BigInt(i);while(x){let k=x.toString(2).length;if(!P.has(k)){P.set(k,[x,z]);break}let [u,v]=P.get(k);x^=u;z^=v;}if(!x)K.push(z)}return K}
let E=blocks.flatMap(b=>Array.from({length:b.d},(_,i)=>v(b.mask,b.deck,1<<i)));
function liftBig(B,x){let y=0n;for(let i=0;i<B.length;i++)if(x>>BigInt(i)&1n)y^=B[i];return y}
function bits(A){return A.reduce((z,a,i)=>z|(BigInt(a)<<BigInt(i)),0n)}
let F=ker(E.map(x=>bits(S.map(y=>pairing(x,y))))).map(x=>liftBig(E,x));

let d=F.length;
let M=[F.map(x=>bits(F.map(y=>pairing(x,y))))];for(let k=0;k<6;k++)M.push(F.map(x=>bits(F.map(y=>pairing(x,action(y,k))))));

function gauss(n,diag,pol){
 let ids=Array.from({length:n},(_,i)=>i),sign=1n,k=0;
 function get(i,j){return Number(pol[i]>>BigInt(j)&1n)}
 for(;;){let i=-1,j=-1;outer:for(let a of ids)for(let b of ids)if(a<b&&get(a,b)){i=a;j=b;break outer}
 if(i<0){if(ids.some(a=>diag[a]))return 0n;return sign*(1n<<BigInt(k+ids.length))}
 if(diag[i]&&diag[j])sign=-sign;k++;
 ids=ids.filter(a=>a!==i&&a!==j);
 let u=ids.map(a=>get(a,j)),v=ids.map(a=>get(a,i));
 for(let a=0;a<ids.length;a++){let t=ids[a];diag[t]^=u[a]*diag[i]^v[a]*diag[j]^u[a]*v[a];}
 for(let a=0;a<ids.length;a++){let t=ids[a],mask=0n;for(let b=0;b<ids.length;b++)if(u[a]*v[b]^v[a]*u[b])mask|=1n<<BigInt(ids[b]);pol[t]^=mask;}
 }
}
function qsum(n,rows){let diag=rows.map((r,i)=>Number(r>>BigInt(i)&1n)),pol=rows.map((r,i)=>r^bits(rows.map(x=>Number(x>>BigInt(i)&1n))));return gauss(n,diag,pol)}

let Q=M[1],zeros=((1n<<BigInt(d))+qsum(d,Q))/2n;
let T=Array.from({length:4},(_,j)=>F.map(x=>bits(F.map(y=>{let z=0n;for(let i=0;i<blocks.length;i++)if(blocks[i].mask>>j&1)z|=y&(15n<<BigInt(4*i));return pairing(x,z)}))));
function count(Twist){
let A=M.concat(Twist),sum=0n;
for(let mask=0;mask<1<<A.length;mask++){let C=F.map((_,i)=>A.reduce((z,m,k)=>mask>>k&1?z^m[i]:z,0n));for(let u=0;u<2;u++)for(let v=0;v<2;v++){let rows=F.map((_,i)=>(u?Q[i]:0n)|C[i]<<BigInt(d)).concat(F.map((_,i)=>(v?Q[i]:0n)<<BigInt(d)));sum+=qsum(2*d,rows)}}
return (sum/(1n<<BigInt(A.length+2))-(3n*zeros-2n))/6n}
for(let [name,Tw] of [["none",[]],["all equal first3, fourth independent",[T[0].map((x,i)=>x^T[1][i]^T[2][i]),T[3]]],["two equal, others independent",[T[0].map((x,i)=>x^T[1][i]),T[2],T[3]]],["fully independent",T]])console.log({name,count:String(count(Tw))});

let seed=73;function rnd(){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed}
let checks=0;
for(let n=1;n<=11;n++)for(let t=0;t<32;t++){let rows=Array.from({length:n},()=>BigInt((rnd()>>>8)&((1<<n)-1))),s=0n;
for(let x=0;x<1<<n;x++){let p=0;for(let i=0;i<n;i++)if(x>>i&1)p^=pop(Number(rows[i])&x)&1;s+=p?-1n:1n}
if(s!==qsum(n,rows))throw Error("direct");checks++}
console.log({checks});
}
