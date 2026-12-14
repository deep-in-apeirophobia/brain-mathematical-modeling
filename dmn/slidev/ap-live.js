// Only the embedded live view follows the Tailscale display. No control key enters AP.
if (location.hash==='#live' && window.parent!==window) {
  const host='http://127.0.0.1:3030'
  document.querySelector('nav').hidden=true
  document.querySelector('main').onclick=null
  window.onkeydown=null
  peers.close()
  addEventListener('message',event=>{
    const state=event.data
    if(event.source!==window.parent || event.origin!==host || state?.type!=='dmn-live')return
    if(!Number.isInteger(state.slide) || state.slide<1 || state.slide>all.length)return
    localGo(state.slide-page)
    window.dispatchEvent(new CustomEvent('dmn-region',{detail:state.region}))
  })
  window.parent.postMessage('dmn-ready',host)
}
