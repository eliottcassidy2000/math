// Reproducible deterministic Hall-core forest descent test; run with Node.js.
// Random hosts, not an exhaustive theorem; mathematical proof in companion note.
function run(n,tries){
let rng=232345;function rand(){rng=(Math.imul(rng,1664525)+1013904223)>>>0;return rng/2**32}
function verts(s){let a=[];while(s){let l=s&-s;a.push(31-Math.clz32(l));s^=l}return a}
function maxcl(A){let C=[];function bk(R,P,X){if(!P&&!X){if(R&(R-1))C.push(R);return;}let U=P|X,u=verts(U).sort((a,b)=>verts(P&A[b]).length-verts(P&A[a]).length)[0];let T=P&~(A[u]||0);for(let v of verts(T)){let z=1<<v;bk(R|z,P&A[v],X&A[v]);P^=z;X|=z;}}bk(0,(1<<n)-1,0);return C;}
function core(C,B){let adj=C.map(c=>B.map((b,i)=>c&b?i:-1).filter(i=>i>=0)),M=Array(B.length).fill(-1),L=Array(C.length).fill(-1);function aug(i,seen){for(let j of adj[i])if(!seen[j]){seen[j]=1;if(M[j]<0||aug(M[j],seen)){M[j]=i;L[i]=j;return true}}return false;}
let d=0;for(let i=0;i<C.length;i++)if(!aug(i,[]))d++;
if(!d)return {d,U:[]};let U=new Set(L.map((j,i)=>j<0?i:-1).filter(i=>i>=0)),Q=[...U];for(let i of Q)for(let j of adj[i])if(M[j]>=0&&!U.has(M[j])){U.add(M[j]);Q.push(M[j]);}return {d,U:Q};}
let stats={tries,initial:0,solved:0,fail:0,merges:0,maxD:0},w=[];
for(let it=0;it<tries;it++){let A=Array(n).fill(0),p=.25+.7*(it%10)/9;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(rand()<p){A[i]|=1<<j;A[j]|=1<<i;}let all=maxcl(A),P=Array.from({length:n},()=>Array(n).fill(0));for(let c of all){let V=verts(c);for(let i of V)for(let j of V)if(i<j)P[i][j]++;}let C=all.filter(c=>{let V=verts(c);return V.every(i=>V.every(j=>i>=j||P[i][j]>1))}),B=Array.from({length:n},(_,i)=>1<<i),seed=[],ds=[];
let {d,U}=core(C,B);if(!d)continue;stats.initial++;stats.maxD=Math.max(stats.maxD,d);
while(d){ds.push(d);let best=null;for(let k of U){let V=verts(C[k]);for(let i of V)for(let j of V)if(i<j){let a=B.findIndex(b=>b>>i&1),b=B.findIndex(b=>b>>j&1);if(a!==b){let mask=(1<<i)|(1<<j),hits=C.filter(x=>(x&mask)===mask).length;if(!best||hits>best.hits||hits===best.hits&&(i<best.i||i===best.i&&j<best.j))best={a,b,i,j,mask,hits}}}}
if(!best){stats.fail++;if(w.length<3)w.push({A,B,C,seed,ds,all,U});break;}
let {a,b,i,j,mask}=best;B[a]|=B[b];B.splice(b,1);C=C.filter(x=>(x&mask)!==mask);seed.push([i,j]);stats.merges++;let r=core(C,B);if(r.d>d)throw Error("monotonicity");d=r.d;U=r.U;
}
if(!d)stats.solved++;
}
return {stats,w}
}
function checkSmallCore(n,tries){let rng=232113;function rand(){rng=(Math.imul(rng,1664525)+1013904223)>>>0;return rng/2**32}function vs(s){let a=[];while(s){let z=s&-s;a.push(31-Math.clz32(z));s^=z}return a}let stats={triples:0,pairs:0},bad=null;for(let t=0;t<tries;t++){let A=Array(n).fill(0),S=Array(n).fill(0),B=Array.from({length:n},(_,i)=>1<<i),p=.3+.6*(t%7)/6,E=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(rand()<p){A[i]|=1<<j;A[j]|=1<<i;E.push([rand(),i,j])}E.sort((a,b)=>a[0]-b[0]);for(let [r,i,j]of E){let a=B.findIndex(b=>b>>i&1),b=B.findIndex(b=>b>>j&1);if(a!==b&&rand()<.8){S[i]|=1<<j;S[j]|=1<<i;B[a]|=B[b];B.splice(b,1)}}let C=[];function bk(R,P,X){if(!P&&!X){if((R&(R-1))&&vs(R).every(i=>!(S[i]&R)))C.push(R);return;}let U=P|X,u=vs(U)[0];for(let v of vs(P&~(A[u]||0))){let z=1<<v;bk(R|z,P&A[v],X&A[v]);P^=z;X|=z;}}bk(0,(1<<n)-1,0);let M=C.map(c=>{let V=vs(c),q=[];for(let i of V)for(let j of V)if(i<j&&!(S[i]&S[j]))q.push([i,j]);return q;});function can(K){let T=S.slice();function rec(k){if(k===K.length)return true;for(let [i,j]of M[K[k]]){let p=T[i],q=T[j];if(p&q)continue;T[i]|=1<<j;T[j]|=1<<i;if(rec(k+1))return true;T[i]=p;T[j]=q;}return false;}return rec(0)}
for(let i=0;i<C.length;i++)for(let j=i+1;j<C.length;j++){stats.pairs++;if(!can([i,j]))throw Error("pair fail");for(let k=j+1;k<C.length;k++){stats.triples++;if(!can([i,j,k]))return {stats,bad:{A,S,C,M,ids:[i,j,k]}}}}
}return {stats,bad}}
for(let n of [9,10,11,12,13,14])console.log(n,JSON.stringify(run(n,10000)));
console.log("small core control",JSON.stringify(checkSmallCore(10,30000)));
