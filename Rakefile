# frozen_string_literal: true

# Rakefile for LinkingNumber
#
#   rake            same as rake build
#   rake build      configure and build (Release) in build/
#   rake test       run the C++ tests with CTest
#   rake mex        build the MATLAB MEX files into toolbox/bin
#   rake matlab_test run the MATLAB tests in batch mode
#   rake doc        build the documentation site in doc_generate/build/html
#   rake doc_install build it and copy it into docs/ (GitHub Pages)
#   rake doc_clean  remove the generated documentation in doc_generate/
#   rake calgo      build the ACM TOMS (CALGO) software zip in build/toms
#   rake paper      build doc_latex/main.pdf with latexmk -lualatex
#   rake timing     timing benchmark vs Qu & James (cached in bench/timing_db.csv)
#   rake timing_NAME re-run one test; rake timing_list, rake timing_table
#   rake clean      remove build/
#
# Environment: BUILD_TYPE (default Release), CMAKE_ARGS (extra configure args),
# LK_SANITIZE (e.g. "address,undefined"), MATLAB (path to the matlab executable).

require 'fileutils'
require 'rbconfig'

ROOT       = __dir__
BUILD_DIR  = File.join(ROOT, 'build')
MEX_BUILD  = File.join(BUILD_DIR, 'matlab') # separate tree: MATLAB toolchain options differ
BUILD_TYPE = ENV.fetch('BUILD_TYPE', 'Release')
JOBS       = (ENV['JOBS'] || begin
                               RbConfig::CONFIG['host_os'] =~ /darwin/ ? `sysctl -n hw.ncpu` : `nproc`
                             rescue StandardError
                               '4'
                             end).to_s.strip

# Run a command line (array form, no shell) and abort the task on failure.
def run(*cmd)
  puts "+ #{cmd.join(' ')}"
  system(*cmd) || abort("command failed: #{cmd.first}")
end

def configure(dir, *extra)
  args = ['cmake', '-S', ROOT, '-B', dir, "-DCMAKE_BUILD_TYPE=#{BUILD_TYPE}"]
  args << "-DLK_SANITIZE=#{ENV['LK_SANITIZE']}" if ENV['LK_SANITIZE']
  args.concat(extra)
  args.concat(ENV['CMAKE_ARGS'].split) if ENV['CMAKE_ARGS']
  run(*args)
end

def cmake_build(dir, *extra)
  run('cmake', '--build', dir, '--config', BUILD_TYPE, '--parallel', JOBS, *extra)
end

def matlab_exe
  return ENV['MATLAB'] if ENV['MATLAB']

  found = `command -v matlab 2>/dev/null`.strip
  return found unless found.empty?

  Dir.glob('/Applications/MATLAB_R*.app/bin/matlab').max
end

desc 'Configure and build the library and the C++ tests (Release)'
task :build do
  configure(BUILD_DIR, '-DLK_BUILD_TESTS=ON')
  cmake_build(BUILD_DIR)
end

desc 'Run the C++ tests (CTest)'
task test: :build do
  run('ctest', '--test-dir', BUILD_DIR, '-C', BUILD_TYPE, '--output-on-failure')
end

desc 'Build the MATLAB MEX files into toolbox/bin'
task :mex do
  configure(MEX_BUILD, '-DLK_BUILD_MATLAB=ON', '-DLK_BUILD_TESTS=OFF')
  cmake_build(MEX_BUILD, '--target', 'mex_lk', 'mex_writhe')
end

desc 'Run the MATLAB tests in batch mode (requires rake mex)'
task matlab_test: :mex do
  matlab = matlab_exe or abort('matlab executable not found (set MATLAB=/path/to/matlab)')
  cmd = "cd('#{File.join(ROOT, 'toolbox')}'); setup; cd('tests'); run_tests"
  run(matlab, '-batch', cmd)
end

# ----------------------------------------------------------------------------
# Documentation (doc_generate/: Doxygen -> doxysphinx -> Sphinx, see
# doc_generate/README-DOC.md). The tools come from the conda environment
# `doxygen-doc` (doc_generate/doxygen-doc-env.yml); DOC_CONDA_ENV overrides its
# name. If doxysphinx is already on PATH (environment active) it is used
# directly.
# ----------------------------------------------------------------------------
DOC_DIR       = File.join(ROOT, 'doc_generate')
DOC_BUILD_DIR = File.join(DOC_DIR, 'build')
DOC_HTML_DIR  = File.join(DOC_BUILD_DIR, 'html')
DOC_SITE_DIR  = File.join(ROOT, 'docs')
PAPER_DIR     = File.join(ROOT, 'doc_latex')

def tool_on_path?(name)
  ENV.fetch('PATH', '').split(File::PATH_SEPARATOR).any? do |dir|
    exe = File.join(dir, name)
    File.file?(exe) && File.executable?(exe)
  end
end

def doc_make_command
  make = ['make', 'html', "BUILD_DIR=#{DOC_BUILD_DIR}"]
  return make if tool_on_path?('doxysphinx')

  conda = ENV['CONDA_EXE']
  conda = 'conda' if conda.nil? || conda.empty?
  env   = ENV.fetch('DOC_CONDA_ENV', 'doxygen-doc')
  [conda, 'run', '--no-capture-output', '-n', env, *make]
end

def doc_warning_count(log)
  return 0 unless File.exist?(log)

  File.readlines(log).count { |l| l.include?('warning:') }
end

desc 'Build the documentation (Doxygen + doxysphinx + Sphinx) in doc_generate/build/html'
task :doc do
  abort 'doxygen not found: install it (e.g. brew install doxygen) and retry' unless tool_on_path?('doxygen')
  Dir.chdir(DOC_DIR) { run(*doc_make_command) }
  index = File.join(DOC_HTML_DIR, 'index.html')
  abort "Sphinx produced no #{index}" unless File.exist?(index)
  %w[doxygen_warnings.log doxygen2_warnings.log].each do |name|
    puts "#{name}: #{doc_warning_count(File.join(DOC_DIR, name))} warning(s)"
  end
  puts "documentation: #{index}"
end

desc 'Build the documentation and copy it into docs/ (published web pages)'
task doc_install: :doc do
  FileUtils.mkdir_p(DOC_SITE_DIR)
  # replace the old site, keeping .nojekyll (needed by GitHub Pages)
  Dir.children(DOC_SITE_DIR).each do |entry|
    next if entry == '.nojekyll'

    FileUtils.rm_rf(File.join(DOC_SITE_DIR, entry))
  end
  FileUtils.cp_r(File.join(DOC_HTML_DIR, '.'), DOC_SITE_DIR)
  FileUtils.touch(File.join(DOC_SITE_DIR, '.nojekyll'))
  puts "documentation updated in #{DOC_SITE_DIR}"
end

desc 'Remove the generated documentation in doc_generate/ (docs/ is left alone)'
task :doc_clean do
  %w[build doxygen doxygen2].each { |d| FileUtils.rm_rf(File.join(DOC_DIR, d)) }
  Dir.glob(File.join(DOC_DIR, '*_warnings.log')).each { |f| FileUtils.rm_f(f) }
end

desc 'Build doc_latex/main.pdf with latexmk (LuaLaTeX)'
task :paper do
  abort 'doc_latex/main.tex not found' unless File.exist?(File.join(PAPER_DIR, 'main.tex'))
  figdir = File.join(PAPER_DIR, 'figures')
  run('make', '-C', figdir) if File.exist?(File.join(figdir, 'Makefile'))
  Dir.chdir(PAPER_DIR) { run('latexmk', '-lualatex', '-interaction=nonstopmode', '-halt-on-error', 'main.tex') }
end

# ----------------------------------------------------------------------------
# Timing benchmark against Qu & James 2021 (bench/, see bench/run_bench.sh).
# Results are kept in a database (bench/timing_db.csv, one row per test) so
# that a test is not re-run unless asked:
#   rake timing             run the tests of the dataset missing from the database
#   rake timing FORCE=1     re-run all of them
#   rake timing_NAME        (re-)run only NAME (e.g. rake timing_glove)
#   rake timing_list        show the database
#   rake timing_table       write the LaTeX table bench/timing_table.tex
# Environment: LK_DATASET (dir with *.bcc, default external/dataset/dataset),
# LK_REFS (reference certificates, default LK_DATASET/reference_certificates),
# TIMEOUT (s per run, default 60; a timeout is stored empty and printed as inf).
# ----------------------------------------------------------------------------
require 'csv'
require 'tmpdir'

BENCH_DIR   = File.join(ROOT, 'bench')
BENCH_BUILD = File.join(BENCH_DIR, 'build')
TIMING_DB   = File.join(BENCH_DIR, 'timing_db.csv')
TIMING_TEX  = File.join(BENCH_DIR, 'timing_table.tex')
LK_DATASET  = File.expand_path(ENV.fetch('LK_DATASET', File.join(ROOT, 'external', 'dataset', 'dataset')))
LK_REFS     = File.expand_path(ENV.fetch('LK_REFS', File.join(LK_DATASET, 'reference_certificates')))
LK_TIMEOUT  = ENV.fetch('TIMEOUT', '60')

def timing_names
  Dir.glob(File.join(LK_DATASET, '*.bcc')).map { |f| File.basename(f, '.bcc') }.sort
end

def timing_db_load
  return [[], {}] unless File.exist?(TIMING_DB)

  tab = CSV.read(TIMING_DB, headers: true)
  [tab.headers, tab.each_with_object({}) { |r, h| h[r['name']] = r.to_h }]
end

def timing_db_save(headers, rows)
  CSV.open(TIMING_DB, 'w') do |csv|
    csv << headers
    rows.keys.sort.each { |k| csv << headers.map { |c| rows[k][c] } }
  end
end

def timing_run(name)
  bcc = File.join(LK_DATASET, "#{name}.bcc")
  abort "no such test: #{bcc}" unless File.exist?(bcc)
  Dir.mktmpdir('lktiming') do |tmp|
    data = File.join(tmp, 'data')
    FileUtils.mkdir_p(data)
    File.symlink(bcc, File.join(data, "#{name}.bcc"))
    out = File.join(tmp, 'row.csv')
    env = { 'TIMEOUT' => LK_TIMEOUT, 'OUT' => out, 'BUILD_DIR' => BENCH_BUILD }
    puts "== timing #{name} (timeout #{LK_TIMEOUT} s)"
    system(env, 'bash', File.join(BENCH_DIR, 'run_bench.sh'), data, LK_REFS) ||
      abort("run_bench.sh failed on #{name}")
    tab = CSV.read(out, headers: true)
    row = tab.first or abort("no result for #{name}")
    row = row.to_h.merge('timeout_s' => LK_TIMEOUT, 'cpu' => `sysctl -n machdep.cpu.brand_string 2>/dev/null`.strip,
                         'date' => Time.now.strftime('%Y-%m-%d %H:%M'))
    headers, rows = timing_db_load
    headers = (headers + row.keys).uniq
    rows[name] = row
    timing_db_save(headers, rows)
    puts "   t_vc_bh=#{row['t_vc_bh']} t_vc_ds=#{row['t_vc_ds']} t_lk=#{row['t_lk']} match_ref=#{row['match_ref']}"
  end
end

desc 'Build the benchmark tools in bench/build'
task :bench_build do
  run('cmake', '-S', BENCH_DIR, '-B', BENCH_BUILD, '-DCMAKE_BUILD_TYPE=Release')
  run('cmake', '--build', BENCH_BUILD, '--parallel', JOBS)
end

desc 'Timing benchmark: run the dataset tests not yet in bench/timing_db.csv (FORCE=1: all)'
task timing: :bench_build do
  names = timing_names
  abort "no *.bcc in #{LK_DATASET} (set LK_DATASET)" if names.empty?
  _, rows = timing_db_load
  todo = ENV['FORCE'] ? names : names.reject { |n| rows.key?(n) }
  puts "#{names.size - todo.size} test(s) already in #{TIMING_DB}, #{todo.size} to run"
  todo.each { |n| timing_run(n) }
end

timing_names.each do |n|
  desc "Timing benchmark: (re-)run only #{n}"
  task "timing_#{n}": :bench_build do
    timing_run(n)
  end
end

def fmt_ms(v)
  v.nil? || v.empty? ? '$\infty$' : format('%.3g', v.to_f / 1000.0)
end

desc 'Show the timing database'
task :timing_list do
  _, rows = timing_db_load
  puts format('%-40s %10s %10s %10s %6s', 'name', 'BH [s]', 'DS [s]', 'LK [s]', 'ref')
  rows.keys.sort.each do |k|
    r = rows[k]
    puts format('%-40s %10s %10s %10s %6s', k, *%w[t_vc_bh t_vc_ds t_lk].map { |c| fmt_ms(r[c]).sub('$\infty$', 'inf') }, r['match_ref'])
  end
end

desc 'Write the LaTeX timing table bench/timing_table.tex from the database'
task :timing_table do
  _, rows = timing_db_load
  abort 'empty timing database: run rake timing' if rows.empty?
  File.open(TIMING_TEX, 'w') do |f|
    rows.keys.sort.each do |k|
      r = rows[k]
      cells = [k.gsub('_', '\_'), r['segments'].to_s, r['curves'].to_s, r['pairs'].to_s,
               fmt_ms(r['t_vc_bh']), fmt_ms(r['t_vc_ds']), fmt_ms(r['t_lk']),
               r['match_ref'] == '1' ? 'yes' : (r['match_ref'] == '0' ? 'no' : '--')]
      f.puts "#{cells.join(' & ')} \\\\"
    end
  end
  puts "table rows written to #{TIMING_TEX}"
end

desc 'Build the ACM TOMS / CALGO software zip in build/toms/LinkingNumber_TOMS.zip'
task :calgo do
  run(File.join(ROOT, 'tools', 'make_toms_package.sh'))
end

desc 'Remove the build/ directory'
task :clean do
  FileUtils.rm_rf(BUILD_DIR)
end

task default: :build
