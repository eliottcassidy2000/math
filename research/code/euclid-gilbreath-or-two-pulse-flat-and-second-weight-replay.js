function pairRun(k,s){
const N=1<<k,d=s+1,B=1<<d,full=(1n<<BigInt(N))-1n;
let masks=Array.from({length:k},(_,j)=>{let v=0n;for(let a=0;a<N;a++)if(!(a>>j&1))v|=1n<<BigInt(a);return v});
function zeta(h){for(let j=0;j<k;j++)h^=(h&masks[j])<<BigInt(1<<j);return h;}
const interior=full^1n^(1n<<BigInt(N-1));
function ok(h){return !(h&~((h<<1n)|(h>>1n))&interior)}
let pc=x=>{let n=0;while(x){x&=x-1;n++}return n};
let pins=0n;for(let j=0;j<N;j++)if(pc((N-1)^j)<=s)pins|=1n<<BigInt(j);
let Z=Array.from({length:N},(_,i)=>zeta(1n<<BigInt(i)));
let flats=[],F0=[];
function rref(piv,i,rows){if(i===d){let F=[0];for(let r of rows)F=F.concat(F.map(x=>x^r));F0.push(F);return;}let p=piv[i], free=[];for(let j=p+1;j<k;j++)if(!piv.includes(j))free.push(j);for(let v=0;v<1<<free.length;v++){let a=1<<p;free.forEach((j,l)=>{if(v>>l&1)a|=1<<j});rref(piv,i+1,[...rows,a]);}}
function comb(a,p){if(a.length===d){rref(a,0,[]);return;}for(let j=p;j<=k-d+a.length;j++)comb([...a,j],j+1)}
comb([],0);
for(let F of F0){let seen=0n;for(let x=0;x<N;x++){if(seen>>BigInt(x)&1n)continue;let mask=0n;for(let y of F)mask|=1n<<BigInt(x^y);seen|=mask;flats.push([mask,zeta(mask)]);}}
let counts={},ex={},fail=[];
for(let x=0;x<N;x++)for(let y=x+1;y<N;y++){
 let p=(1n<<BigInt(x))|(1n<<BigInt(y)),h=Z[x]^Z[y],type;
 if(ok(h))type="2";
 else if(h&pins& ((~h&pins)<<1n)&((~h&pins)>>1n)&interior)type="impossible";
 else {let best=B+4,witness=null;for(let [mask,z] of flats){let t=(mask&p)===p?B-2:mask&p?B:B+2;if(t>=best)continue;if(ok(h^z)){best=t;witness=mask.toString(16);if(t===B-2)break;}}type=best===B+4?"noFlat":String(best);if(type==="noFlat")fail.push([x,y]);ex[type]??={x,y,witness};}
 counts[type]=(counts[type]||0)+1;
}
return {k,s,flats:flats.length,counts,ex,fail:fail.slice(0,50)};
}
function pairSearch(k,s,targets){
const N=1<<k,d=s+1,B=1<<d,full=(1n<<BigInt(N))-1n;
let masks=Array.from({length:k},(_,j)=>{let v=0n;for(let a=0;a<N;a++)if(!(a>>j&1))v|=1n<<BigInt(a);return v});
function zeta(h){for(let j=0;j<k;j++)h^=(h&masks[j])<<BigInt(1<<j);return h;}
const interior=full^1n^(1n<<BigInt(N-1));
function ok(h){return !(h&~((h<<1n)|(h>>1n))&interior)}
let pc=x=>{let n=0;while(x){x&=x-1;n++}return n};
let pins=0n;for(let j=0;j<N;j++)if(pc((N-1)^j)<=s)pins|=1n<<BigInt(j);
let Z=Array.from({length:N},(_,i)=>zeta(1n<<BigInt(i)));
let flats=[],F0=[];
function rref(piv,i,rows){if(i===d){let F=[0];for(let r of rows)F=F.concat(F.map(x=>x^r));F0.push(F);return;}let p=piv[i], free=[];for(let j=p+1;j<k;j++)if(!piv.includes(j))free.push(j);for(let v=0;v<1<<free.length;v++){let a=1<<p;free.forEach((j,l)=>{if(v>>l&1)a|=1<<j});rref(piv,i+1,[...rows,a]);}}
function comb(a,p){if(a.length===d){rref(a,0,[]);return;}for(let j=p;j<=k-d+a.length;j++)comb([...a,j],j+1)}
comb([],0);
for(let F of F0){let seen=0n;for(let x=0;x<N;x++){if(seen>>BigInt(x)&1n)continue;let mask=0n;for(let y of F)mask|=1n<<BigInt(x^y);seen|=mask;flats.push([mask,zeta(mask)]);}}
let rng=1234567;function rn(n){rng=(Math.imul(rng,1664525)+1013904223)>>>0;return (rng>>>8)%n}
let out=[];
for(let [x,y] of targets){let a=1n<<BigInt(x),b=1n<<BigInt(y),p=a|b,h=Z[x]^Z[y];let good=null,tries=0;
let A=flats.filter(([m])=>m&a),Bboth=flats.filter(([m])=>!(m&a)&&!(m&b)),By=flats.filter(([m])=>!(m&a)&&(m&b));
for(;tries<1000000;tries++){let F=A[rn(A.length)],Gset=F[0]&b?Bboth:By,G=Gset[rn(Gset.length)],z=F[0]^G[0];if((()=>{let v=z,c=0;while(v){v&=v-1n;c++}return c})()!==3*B/2)continue;if(!ok(h^F[1]^G[1]))continue;good={x,y,tries:tries+1,f:(p^z).toString(16),flat1:F[0].toString(16),flat2:G[0].toString(16)};break;}
out.push(good||{x,y,tries});
}return out;}
const runs=[pairRun(4,2),pairRun(5,2),pairRun(6,2),pairRun(5,3),pairRun(6,3)];console.log(JSON.stringify(runs));
for(const R of [runs[1],runs[2],runs[4]]){const w=pairSearch(R.k,R.s,R.fail);if(w.some(x=>!x.f))throw Error('second-weight witness missing');console.log(JSON.stringify(w));}
