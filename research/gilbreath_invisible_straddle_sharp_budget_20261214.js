const W=[[3,6,[29881,29917,29921,29927,29947],[66361,66373,66377,66383,66403],9,3],[3,12,[167449,167471,167483,167491,167521],[762409,762479,762491,762499,762529],6,18],[4,6,[5209,5227,5231,5233,5237,5261],[16141,16183,16187,16189,16193,16217],3,9],[4,12,[746777,746791,746797,746807,746813,746839],[1305449,1305511,1305517,1305527,1305533,1305559],6,18],[5,6,[199657,199669,199673,199679,199687,199697,199721],[601981,602029,602033,602039,602047,602057,602081],3,15],[5,12,[5620721,5620787,5620793,5620799,5620801,5620807,5620837],[9073289,9073307,9073313,9073319,9073321,9073327,9073357],18,6],[6,6,[2252917,2252927,2252933,2252941,2252947,2252951,2252953,2252983],[2493877,2493923,2493929,2493937,2493943,2493947,2493949,2493979],12,6],[7,6,[6510967,6511003,6511007,6511013,6511019,6511027,6511031,6511033,6511049],[10435531,10435543,10435547,10435553,10435559,10435567,10435571,10435573,10435589],9,3]];
function prime(n){if(n<2)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true}
function array(p){let v=p.slice(1).map((x,i)=>(x-p[i])/2),rows=[v],signs=[];while(v.length>1){const w=v.slice(1).map((x,i)=>v[i]-x);signs.push(w.map(Math.sign));v=w.map(Math.abs);rows.push(v);}return {rows,signs}}
for(const [depth,M,p,q,a,b] of W){
 for(const P of [p,q]){const found=[];for(let n=P[0];n<=P.at(-1);n++)if(prime(n))found.push(n);if(String(found)!==String(P))throw Error('not consecutive');}
 if(p.some((x,i)=>(x-q[i])%(2*M)))throw Error('prime labels');
 const A=array(p),B=array(q);
 if(String(A.rows[0].slice(1))!==String(B.rows[0].slice(1)))throw Error('right tape');
 if(A.rows.some((r,t)=>r.some((v,i)=>(v-B.rows[t][i])%M)))throw Error('entire modular triangle');
 if(A.signs.slice(0,-1).some((s,i)=>String(s)!==String(B.signs[i])))throw Error('prefix signs');
 if(A.signs.at(-1)[0]*B.signs.at(-1)[0]!==-1)throw Error('last signs');
 if(A.rows[depth][0]!==a||B.rows[depth][0]!==b||a===b)throw Error('apex');
}
console.log('Checked '+W.length+' pairs of consecutive-prime blocks, including every modular row.');
