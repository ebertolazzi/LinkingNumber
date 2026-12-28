function run_tests
%RUN_TESTS  Run the self-checking MATLAB tests (used by "rake matlab_test").
%   The legacy scripts test0..test4 and test_paper* are interactive demos
%   (they plot); only the ones that finish quickly are executed here, with
%   invisible figures.

  set( 0, 'DefaultFigureVisible', 'off' );
  cleaner = onCleanup( @() set( 0, 'DefaultFigureVisible', 'on' ) );

  test_mex;

  demos = { 'test0', 'test1', 'test2', 'test3', 'test_paper1' };
  for k = 1:numel( demos )
    fprintf( 1, '--- %s\n', demos{k} );
    feval( demos{k} );
    close all;
  end
  fprintf( 1, 'run_tests: done\n' );
end
