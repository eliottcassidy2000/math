// Run: node research/fermat_physical_gilbreath_octagon_integral_replay_20261214.mjs
const result=(()=>{
const assert=(b)=>{if(!b)throw Error("assert")};
const points=[[2,1],[1,2],[-1,2],[-2,1],[-2,-1],[-1,-2],[1,-2],[2,-1]];
const mons=d=>{let out=[];for(let t=d;t>=0;t--)for(let u=d-t;u>=0;u--)out.push([t,u,d-t-u]);return out};
const ix=(d,t,u)=>{let j=d-t;return j*(j+1)/2+j-u;};
const poly=(d,fn)=>mons(d).map(x=>BigInt(fn(...x)));
const mul=(a,da,b,db)=>{let c=poly(da+db,()=>0),am=mons(da),bm=mons(db);
 for(let i=0;i<a.length;i++)if(a[i])for(let j=0;j<b.length;j++)if(b[j])c[ix(da+db,am[i][0]+bm[j][0],am[i][1]+bm[j][1])]+=a[i]*b[j];return c};
const prod=(a,da,b,db)=>a.map((ai,i)=>mul(ai,da,b[i],db));
const bin=(n,j)=>{let v=1n;for(let i=1;i<=j;i++)v=v*BigInt(n-i+1)/BigInt(i);return v};
const enc=(cols,d)=>{
 let out=cols[0].slice();
 for(let z=0;z<8;z++){
   let a=cols[(z+1)%8].map((v,j)=>v-cols[z][j]), m=mons(d);
   if(z%2===1){
    const isU=z===1||z===5;
    for(let i=0;i<a.length;i++){let exponent=m[i][isU?1:2];if(!exponent)assert(!a[i]);else if(exponent===1){assert(!(a[i]%2n));out.push(a[i]/2n)}else out.push(a[i]);}
   }else if(z===0||z===4){
    // u=l+v, expand and encode (2l,l^2).
    let y=poly(d,()=>0);
    for(let i=0;i<a.length;i++)for(let j=0;j<=m[i][1];j++)y[ix(d,m[i][0],j)]+=bin(m[i][1],j)*a[i];
    for(let i=0;i<y.length;i++){let exponent=m[i][1];if(!exponent)assert(!y[i]);else if(exponent===1){assert(!(y[i]%2n));out.push(y[i]/2n)}else out.push(y[i]);}
   }else{
    // v=l-u (l=u+v), with variable l as exponent position 1 and the old u at position 2.
    let y=poly(d,()=>0);
    for(let i=0;i<a.length;i++)for(let j=0;j<=m[i][2];j++)y[ix(d,m[i][0],j)]+=bin(m[i][2],j)*a[i]*((m[i][2]-j)%2?-1n:1n);
    for(let i=0;i<y.length;i++)if(m[i][1]>=2){out.push(y[i]);y[ix(d,m[i][0],m[i][1]-2)]-=2n*y[i];}
    for(let i=0;i<y.length;i++){let [_t,l,u]=m[i];if(l>=2)continue;let div=l===1?2n:u>=4?1n:u>=2?4n:0n;if(!div){assert(!y[i]);continue}assert(!(y[i]%div));out.push(y[i]/div);}
   }
 }
 return out;
};
const marks0=points.map(([u,v])=>{let e=Math.sign(u),h=Math.sign(v),s=Math.sign(Math.abs(u)-Math.abs(v));return [[1,0,0],[0,1,0],[0,0,1],[0,e,0],[0,0,h],[0,s*e,-s*h]].map(v=>v.map(BigInt));});
const make=(tents)=>{
 let marks=marks0.map((m,i)=>[...m,...tents.map(q=>Math.floor(i/2)===q?m[3].map((x,j)=>x+m[4][j]-m[5][j]):[0n,0n,0n])]);
 return marks[0].map((_,i)=>marks.map(m=>m[i]));
};
const d2=m=>m.map(([a,b,c])=>[a-a*a,2n*b-2n*a*b,2n*c-2n*a*c,b-b*b,-2n*b*c,c-c*c].map(n=>n/2n));
const snf=(cols)=>{
 let A=cols[0].map((_,i)=>cols.map(c=>c[i])),m=A.length,n=A[0].length;
 const rowAdd=(i,j,q)=>{for(let l=0;l<n;l++)A[i][l]+=q*A[j][l]};
 const colAdd=(i,j,q)=>{for(let l=0;l<m;l++)A[l][i]+=q*A[l][j]};
 const rowSwap=(i,j)=>{[A[i],A[j]]=[A[j],A[i]]};
 const colSwap=(i,j)=>{for(let l=0;l<m;l++)[A[l][i],A[l][j]]=[A[l][j],A[l][i]]};
 const abs=(x)=>x<0n?-x:x, out=[];
 for(let k=0;k<Math.min(m,n);k++){
 let rr=-1,cc=-1;for(let i=k;i<m;i++)for(let j=k;j<n;j++)if(A[i][j]&&(rr<0||abs(A[i][j])<abs(A[rr][cc]))){rr=i;cc=j};
 if(rr<0)break;rowSwap(k,rr);colSwap(k,cc);
 pivot:while(true){
 for(let i=k+1;i<m;i++)if(A[i][k]){rowAdd(i,k,-(A[i][k]/A[k][k]));if(A[i][k])rowSwap(i,k);continue pivot;}
 for(let j=k+1;j<n;j++)if(A[k][j]){colAdd(j,k,-(A[k][j]/A[k][k]));if(A[k][j])colSwap(j,k);continue pivot;}
 for(let i=k+1;i<m;i++)for(let j=k+1;j<n;j++)if(A[i][j]%A[k][k]){rowAdd(k,i,1n);continue pivot;}
 break;}out.push(abs(A[k][k]).toString());}
 return {ambient:m,rank:out.length,torsion:out.filter(x=>x!=="1")};
};
const run=(tent,reads,degree,again=[])=>{
 const a=make(tent),gen=[...a.map(v=>[1,v]),...reads.map(i=>[2,d2(a[i])]),...again.map(i=>[4,d4(d2(a[i]))])];
 let cols=[];
 function walk(rest,lo,w,part){
   if(!rest){cols.push(enc(part,degree));return;}
   for(let i=lo;i<gen.length;i++){let [d,v]=gen[i];if(d<=rest)walk(rest-d,i,w+d,part?prod(part,w,v,d):v);}
 }walk(degree,0,0,null);
 const info=snf(cols);
 // Dimension of the sum of the edge ideals in this degree: all
 // transverse-positive monomials except four? Count the monomial support
 // directly: J_u+J_v contains every monomial divisible by u or v
 // with coefficients 2, by either u² or v² without 2.
 const sumRank=mons(degree).length-1;
 return {...info,nCols:cols.length,edgeRank:info.ambient-sumRank};
};
const d4=m=>m.map(a=>{
 const d=2,o=poly(4,()=>0), ex=mons(d);
 for(let i=0;i<a.length;i++){let [t,u,v]=ex[i];
   for(let j=0;j<=u;j++)for(let k=0;k<=v;k++){
     let tj=2*t+(u-j)+(v-k), uj=u+j;
     o[ix(4,tj,uj)]+=a[i]*bin(u,j)*bin(v,k)*(2n**BigInt(u+v-j-k));
   }
 }
 return mul(a,2,a,2).map((x,i)=>{assert(!((o[i]-x)%2n));return (o[i]-x)/2n;});
});
const use=[3,4,5,6,7,8];

const base=[1,2,3,4].map(d=>run([0,1,3],use,d));
const twice=run([0,1,3],use,4,[7,8]);
const one=run([0,1,3],use,4,[7]);
const other=run([0,1,3],use,4,[8]);
const actual=[run([],[],2),run([],[3,4,5],2)];
assert(base.every((x,i)=>x.rank===[9,27,53,87][i]&&x.rank===x.edgeRank));
assert(base.slice(0,3).every(x=>!x.torsion.length)&&String(base[3].torsion)==="4,4");
assert(twice.rank===87&&!twice.torsion.length&&String(one.torsion)==="4"&&String(other.torsion)==="4");
assert(actual[0].rank===18&&actual[0].torsion.join()==="2,2,2,2,2"&&actual[1].rank===19&&actual[1].torsion.join()==="2,2,2");
return {base,twice,one,other,actual};
})();
console.log(JSON.stringify(result,null,2));
