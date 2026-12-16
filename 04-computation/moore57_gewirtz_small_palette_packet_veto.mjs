// Exact proof replay, no runtime dependencies. GAP PrimGrp (56,5), pinned source in note.
const strings=[
 "(1,2)(4,6)(7,10)(8,12)(9,13)(14,19)(15,21)(16,22)(17,24)(18,25)(20,28)(23,31)(27,34)(29,37)(33,40)(39,45)(41,48)(42,50)(43,51)(44,53)(49,55)",
 "(1,3,5,8,10,15)(2,4,7,11,16,23)(6,9,14,20,29,38)(12,17,22,30,21,25)(13,18,26,33,41,49)(19,27,35,43,52,31)(24,32,39,46,50,55)(28,36,44,53,56,48)(34,42)(37,45,51,40,47,54)"
];
const n=56, id=Array.from({length:n},(_,i)=>i), keyof=p=>String.fromCharCode(...p);
const gens=strings.map(s=>{const p=id.slice();for(const m of s.matchAll(/\(([\d,]+)\)/g)){
 const c=m[1].split(",").map(x=>+x-1);c.forEach((x,i)=>p[x]=c[(i+1)%c.length]);
}return p});
const all=[id],seen=new Set([keyof(id)]);
for(let i=0;i<all.length;i++)for(const g of gens){const p=all[i].map(x=>g[x]), k=keyof(p);if(!seen.has(k)){seen.add(k);all.push(p);}}
const data=all.map(p=>{let w=0,mask=0n;for(let i=0;i<n;i++)if(p[i]===i){w++;mask|=1n<<BigInt(i);}return {p,w,mask};});
const bins={};for(const g of data)if(g.w<n)bins[g.w]=(bins[g.w]??0)+1;
if(all.length!==80640||JSON.stringify(bins)!=='{"0":40920,"1":16128,"2":16520,"4":6300,"6":336,"8":315,"14":120}')throw Error(JSON.stringify(bins));
const dis=(a,b)=>a.p.every((v,i)=>v!==b.p[i]);
const six=data.filter(g=>g.w===6),eight=data.filter(g=>g.w===8),fourteen=data.filter(g=>g.w===14),zero=data.filter(g=>g.w===0);
if(fourteen.some(g=>[...fourteen,...eight].some(h=>dis(g,h))))throw Error('14 compatibility');
function hasClique(L,k){if(!k)return true;if(L.length<k)return false;return L.some((g,i)=>hasClique(L.slice(i+1).filter(h=>dis(g,h)),k-1));}
function checkEight(C,L){
 if(C.length===4)throw Error('four 8s');
 if(C.length&&hasClique(six.filter(g=>C.every(h=>dis(g,h))),[0,7,5,3][C.length]))throw Error('too many compatible 6s');
 for(let i=0;i<L.length;i++)checkEight([...C,L[i]],L.slice(i+1).filter(g=>dis(g,L[i])));
}
checkEight([],eight);
const a=fourteen.find(g=>keyof(g.p)===keyof(gens[0]));
if(!a)throw Error('anchor');
const inv=p=>{const z=[];p.forEach((v,i)=>z[v]=i);return z};
const orbit=new Set();for(const g of all){const gi=inv(g);orbit.add(keyof(g.map((_,i)=>g[a.p[gi[i]]])));}
if(orbit.size!==120)throw Error('14 not one class');
const bs=six.filter(g=>dis(g,a)), zs=zero.filter(g=>dis(g,a));
const dict=new Map();
for(const g of data.filter(g=>(g.w===2||g.w===4)&&dis(g,a))){const key=g.mask.toString();if(!dict.has(key))dict.set(key,[]);dict.get(key).push(g);}
const M4=[...dict.values()].filter(L=>L[0].w===4);
const full=(1n<<56n)-1n, eightDist={},nineDist={},sixCliques={};
function alternatives(bank,allowed,freq){
 const masks=new Uint32Array(2*n);
 for(const g of bank)for(let i=0;i<n;i++){const v=g.p[i];masks[2*i+(v>>5)]|=1<<(v&31);}
 const out=new Set(), tmp=new Uint8Array(n);
 for(const p of bank)for(const h of fourteen){
  let yes=true;
  for(let i=0;i<n;i++){
   const v=p.p[h.p[i]];
   if(v===i||!(masks[2*i+(v>>5)]>>>(v&31)&1)){yes=false;break;}
   tmp[i]=v;
  }
  if(yes)out.add(keyof(tmp));
 }
 if(out.size>=allowed)throw Error('possible small trade');
 freq[out.size]=(freq[out.size]??0)+1;
}
function check(S,cover){
 const ok=g=>S.every(h=>dis(g,h));
 if(S.length===7){
  alternatives([a,...S],7,eightDist);
  for(const g of zs)if(ok(g))alternatives([a,...S,g],8,nineDist);
 }
 if(S.length===6){
  for(const L of M4){const m=L[0].mask;if(m&cover)continue;
   const M=dict.get((full^(m|cover)).toString());if(!M)continue;
   for(const g of L)if(ok(g))for(const h of M)if(ok(h)&&dis(g,h))alternatives([a,...S,g,h],8,nineDist);
  }
 }
 if(S.length===5){
  for(let i=0;i<M4.length;i++){
   const L=M4[i],m=L[0].mask;if(m&cover)continue;
   for(let j=i+1;j<M4.length;j++){
    const M=M4[j],u=M[0].mask;if(u&(cover|m))continue;
    const K=dict.get((full^(cover|m|u)).toString());if(!K||K[0].mask<=u)continue;
    for(const g of L)if(ok(g))for(const h of M)if(ok(h)&&dis(g,h))
      for(const v of K)if(ok(v)&&dis(g,v)&&dis(h,v))alternatives([a,...S,g,h,v],8,nineDist);
   }
  }
 }
}
function visit(S,L,cover){
 if(S.length>=5){sixCliques[S.length]=(sixCliques[S.length]??0)+1;check(S,cover);}
 if(S.length===7)return;
 for(let i=0;i<L.length;i++)visit([...S,L[i]],L.slice(i+1).filter(g=>dis(g,L[i])),cover|L[i].mask);
}
visit([],bs,a.mask);
const out={bins,compatibleSix:bs.length,sixCliques,eightDist,nineDist};
if(JSON.stringify(eightDist)!=='{"0":24}'||JSON.stringify(nineDist)!=='{"0":9504,"1":48}')throw Error(JSON.stringify(out));
console.log(JSON.stringify(out));
