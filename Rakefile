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
#   rake paper      build doc_latex/main.pdf with latexmk -lualatex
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

desc 'Remove the build/ directory'
task :clean do
  FileUtils.rm_rf(BUILD_DIR)
end

task default: :build
