// Shared by Slidev and the standalone AP export.
if (typeof window !== 'undefined' && !window.dmnRegions) {
  window.dmnRegions = true
  const channel = window.BroadcastChannel && new BroadcastChannel('dmn-overview-v1')
  const root = document.documentElement
  function show(value, share = true) {
    if (!['front','back','side',''].includes(value) && !/^net-[a-z]+$/.test(value)) return
    root.dataset.dmn = value
    for (const part of document.querySelectorAll('.links-map [data-region]')) {
      part.classList.toggle('highlighted',part.dataset.region===value)
    }
    if (share) channel?.postMessage(value)
  }
  if (channel) channel.onmessage = e => show(e.data,false)
  const target = e => e.target.closest?.(':is(.overview,.links-map) [data-region]')
  document.addEventListener('pointerover', e => {
    if (e.pointerType === 'mouse' && target(e)) show(target(e).dataset.region)
  },true)
  document.addEventListener('pointerout', e => {
    const node=target(e)
    if (e.pointerType==='mouse' && node && !node.contains(e.relatedTarget)) show('')
  },true)
  document.addEventListener('click', e => {
    const node=target(e)
    if (!node) return
    e.stopPropagation()
    const value=node.dataset.region
    show(e.pointerType!=='mouse' && root.dataset.dmn===value ? '' : value)
  },true)
  window.addEventListener('hashchange',()=>show('',false))
  window.addEventListener('dmn-region',e=>show(e.detail))
}
