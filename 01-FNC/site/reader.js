// Keep links in sync during MyST client-side navigation.
(() => {
 const base='/computational-math-books';
 function sync(){
  const route=location.pathname.slice(base.length).replace(/\/index\.html$/, '/').replace(/\.html$/, '');
  const dest='https://fncbook.com'+(route || '/')+location.hash;
  for (const a of document.querySelectorAll('a[href^="https://fncbook.com"]')) {
   if(a.textContent.trim()==='English' && a.href!==dest){a.href=dest;a.title='阅读本节英文原文';}
  }
  document.documentElement.lang='zh-CN';
 }
 let queued=false;
 new MutationObserver(()=>{if(!queued){queued=true;requestAnimationFrame(()=>{queued=false;sync()})}}).observe(document.body,{childList:true,subtree:true});
 addEventListener('hashchange',sync);addEventListener('popstate',sync);sync();
})();
