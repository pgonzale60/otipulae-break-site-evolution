-- pandoc Lua filter for build_pdf.py (markdown -> Typst PDF).
-- Metadata: figdir (absolute PNG directory), msdir (absolute manuscript directory),
-- supplement (supplement PDF file name), datadoi (optional URL replacing links to repository files).

local figdir, msdir, supplement, datadoi

local function raw(s) return pandoc.RawBlock("typst", s) end

local function is_legend(para)
  local first = para.content[1]
  if not first then return false end
  if first.t == "Strong" and pandoc.utils.stringify(first):match("^Fig%. %d") then return true end
  return false
end

-- Alt text is supplied with the figures at submission, not printed in the review PDF;
-- it stays in draft.md and <stem>.legend.md.
local function is_alt_text(para)
  return pandoc.utils.stringify(para):match("^Alt text:") ~= nil
end

function Meta(meta)
  figdir = pandoc.utils.stringify(meta.figdir or "")
  msdir = pandoc.utils.stringify(meta.msdir or "")
  supplement = pandoc.utils.stringify(meta.supplement or "")
  datadoi = pandoc.utils.stringify(meta.datadoi or "")
end

function Image(img)
  if figdir ~= "" and img.src:match("%.png$") then
    img.src = figdir .. "/" .. img.src:match("([^/]+)$")
  end
  img.attributes.width = "100%"
  return img
end

function Link(link)
  local t = link.target
  if t == "supplementary.md" or t == "data-availability.md" then
    link.target = supplement
  elseif not t:match("^%a[%w+.-]*:") and not t:match("^#") then
    -- The deposit mirrors the repository layout (data-availability.md), so the DOI stands in for every file.
    link.target = datadoi ~= "" and datadoi or ("file://" .. msdir .. "/" .. t)
  end
  return link
end

function Para(para)
  -- A figure starts a fresh page so it is never squeezed below a paragraph.
  if #para.content == 1 and para.content[1].t == "Image" then
    return { raw("#pagebreak(weak: true)"), para }
  end
  if is_alt_text(para) then
    return {}
  end
  if is_legend(para) then
    return { raw("#[#set text(size: 9pt)"), para, raw("]") }
  end
end

function Header(h)
  if h.level == 2 and pandoc.utils.stringify(h) == "Discussion" then
    return { raw("#pagebreak(weak: true)"), h }
  end
end

function Div(div)
  if div.classes:includes("table-page") then
    return { raw("#pagebreak(weak: true)"), raw([[#[
#show table: set text(size: 11pt)
#show table: set par(justify: false)
#set table(inset: (x: 5pt, y: 8pt), stroke: (x: none, y: 0.35pt + luma(195)))
#show table.cell.where(y: 0): set text(weight: "bold")
]]), div, raw("]"), raw("#pagebreak(weak: true)") }
  end
  -- Supplementary figure legends: the whole block, title included, in the legend size.
  if div.classes:includes("legend") then
    return { raw("#[#set text(size: 9pt)\n#show heading: set text(size: 10pt)"), div, raw("]") }
  end
end

-- Run Meta first so the other handlers see the metadata.
return { { Meta = Meta }, { Image = Image, Link = Link, Para = Para, Header = Header, Div = Div } }
