document.addEventListener('DOMContentLoaded',()=>{
 const a=document.getElementById('original');if(!a)return;
 const base=a.href;const sync=()=>{a.href=base+location.hash};sync();addEventListener('hashchange',sync);
});
