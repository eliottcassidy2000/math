#!/usr/bin/env node
'use strict';
const assert=require('node:assert/strict');
for(const [a,s] of [[52,1],[60,1],[112,5]]){
  const N=5*a+s, adj=Array.from({length:N},()=>new Set());
  function add(u,v){adj[u].add(v);adj[v].add(u);}
  for(let i=0;i<5;i++) for(let u=0;u<a;u++) for(let v=0;v<a;v++)
    if(u!==0||v!==0)add(i*a+u,((i+1)%5)*a+v);
  for(let i=0;i<5;i++)add(5*a,i*a);
  assert(15*s+37<=a);
  for(let u=0;u<N;u++)
    for(const v of adj[u]) if(u<v) for(const w of adj[v]) assert(!adj[u].has(w));
  const type=u=>u<5*a?Math.floor(u/a):0;
  let best=Infinity;
  for(let skip=0;skip<5;skip++){
    const color=i=>((i-(skip+1)+5)%5)%2;
    let uncut=0;
    for(let u=0;u<N;u++)for(const v of adj[u])if(u<v&&color(type(u))===color(type(v)))++uncut;
    best=Math.min(best,uncut);
  }
  assert(25*best<=N*N);
  console.log({N,s,best});
}
