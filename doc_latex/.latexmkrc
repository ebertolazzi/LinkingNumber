# Build with LuaLaTeX (acmart loads unicode-math; main.tex overrides fonts with Fira)
$pdf_mode = 4;
$lualatex = 'lualatex -interaction=nonstopmode -file-line-error %O %S';
$bibtex_use = 2;
