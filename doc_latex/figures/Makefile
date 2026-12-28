# Build every standalone figure (*.tex except the shared preamble) into a PDF.
#   make            build all figures
#   make clean      remove auxiliary files
#   make distclean  also remove the figure PDFs
LATEXMK ?= latexmk -lualatex -interaction=nonstopmode -file-line-error
SRC  := $(filter-out lkfig-preamble.tex,$(wildcard *.tex))
PDFS := $(SRC:.tex=.pdf)

.PHONY: all clean distclean
all: $(PDFS)

%.pdf: %.tex lkfig-preamble.tex
	$(LATEXMK) $<

clean:
	$(LATEXMK) -c >/dev/null 2>&1 || true
	rm -f *.aux *.log *.fls *.fdb_latexmk *.xdv *.synctex.gz

distclean: clean
	rm -f $(PDFS)
