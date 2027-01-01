const finder = document.querySelector(".find")
if (finder) {
  const input = finder.querySelector("input")
  const rows = [...document.querySelectorAll("tbody tr")]
  const key = s => s.toLowerCase().replace(/[\s-]/g, "")
  finder.hidden = false
  input.addEventListener("input", () => {
    let count = 0
    for (const row of rows) {
      row.hidden = !key(row.cells[0].innerText || row.cells[0].textContent).includes(key(input.value))
      if (!row.hidden) count++
    }
    finder.querySelector("output").value = count + " / " + rows.length
  })
}
const toc = document.querySelector("aside details")
if (toc && window.matchMedia("(max-width:820px)").matches) toc.open = false
