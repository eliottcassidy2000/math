// node: exact rank of the usable-line orbit vectors in their defining characteristic.
// Partition the finite labels into arbitrary first/second classes of the required sizes.
const plans=[[3,1,[]],[5,1,[]],[7,1,[]],[11,1,[]],[3,2,[1,0]],[5,2,[3,0]],[3,3,[2,2,0]]];
function run(p,f,g){
 const q=p**f,A=(q-1)/2, m=a=>(a%p+p)%p;
 const digits=x=>Array.from({length:f},(_,j)=>Math.floor(x/p**j)%p);
 const enc=a=>a.reduce((s,v,j)=>s+m(v)*p**j,0);
 const ds=Array.from({length:q},(_,i)=>digits(i));
 const sub=(a,b)=>enc(ds[a].map((x,j)=>x-ds[b][j]));
 const mul=(a,b)=>{const h=Array(2*f-1).fill(0);for(let i=0;i<f;i++)for(let j=0;j<f;j++)h[i+j]=m(h[i+j]+ds[a][i]*ds[b][j]);
 for(let i=h.length-1;i>=f;i--)for(let j=0;j<f;j++)h[i-f+j]=m(h[i-f+j]-h[i]*g[j]);return enc(h.slice(0,f));};
 const sq=new Set();for(let x=1;x<q;x++)sq.add(mul(x,x));if(sq.size!==A)throw Error('field');
 const chi=x=>x===0?0:sq.has(x)?1:-1,rows=[];
 for(let b=A;b<q;b++)for(const sign of [-1,1])rows.push([...Array.from({length:q},(_,t)=>m(1+sign*chi(sub(t,b)))),1]);
 for(let a=0;a<A;a++)for(let b=A;b<q;b++)rows.push([...Array.from({length:q},(_,t)=>m(1+chi(mul(sub(t,a),sub(t,b))))),2]);
 let rank=0;
 for(let j=0;j<=q;j++){const i=rows.findIndex((r,k)=>k>=rank&&r[j]);if(i<0)continue;
 [rows[rank],rows[i]]=[rows[i],rows[rank]];
 const u=Array.from({length:p},(_,i)=>i).find(x=>m(x*rows[rank][j])===1);
 for(let k=rank+1;k<rows.length;k++){const c=m(rows[k][j]*u);if(c)for(let l=j;l<=q;l++)rows[k][l]=m(rows[k][l]-c*rows[rank][l]);}
 rank++;
 }
 if(rank!==q+1)throw Error([q,rank]);return {q,rank};
}
console.log(plans.map(a=>run(...a)));
