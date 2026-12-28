#!/usr/bin/env ruby
# frozen_string_literal: true

# Doxygen input filter for the MATLAB functions of toolbox/lib.
# lk.m and writhe.m carry a standard MATLAB help block (the `%` comments right
# after the `function` line, shown by `help lk`). m2cpp.pl only reads `%>`
# comments placed before the declaration, so move the help block in front of
# the `function` line as a verbatim `%>` block, then run m2cpp.pl.
src   = File.readlines(ARGV.fetch(0))
fidx  = src.index { |l| l =~ /^\s*function\b/ }
if fidx
  j = fidx + 1
  j += 1 while j < src.size && src[j] =~ /^\s*%/
  help = src[(fidx + 1)...j].map { |l| l.sub(/^\s*%/, '').rstrip }
  unless help.empty?
    block = ["%> \\verbatim\n"] + help.map { |l| "%> #{l}\n" } + ["%> \\endverbatim\n"]
    src = src[0...fidx] + block + [src[fidx]] + src[j..]
  end
end
require 'tempfile'
Tempfile.create(['mhelp', '.m']) do |tmp|
  tmp.write(src.join)
  tmp.flush
  print IO.popen([File.join(__dir__, 'm2cpp.pl'), tmp.path], &:read)
end
