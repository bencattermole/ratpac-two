let
  environment = builtins.getFlake
    (toString ../../../nix-env);

  system = builtins.currentSystem;

  pkgs = import environment.inputs.nixpkgs {
    inherit system;
  };

  baseRatpac =
    environment.inputs.liquido-nix.packages.${system}.liquido-ratpac;

  ratpac = baseRatpac.overrideAttrs (old: {
    src = builtins.path {
      path = ../..;
      name = "ratpac2-ci-source";
    };
  });

  python = pkgs.python3.withPackages (ps: [
    ps.numpy
    ps.awkward
    ps.uproot
  ]);

in {
  inherit ratpac;

  shell = pkgs.mkShell {
    inputsFrom = [ ratpac ];

    packages = [
      ratpac
      pkgs.cmake
      pkgs.pkg-config
      pkgs.gnumake
      python
    ];

    shellHook = ''
      export RATROOT="${ratpac}"
      export CMAKE_PREFIX_PATH="${ratpac}''${CMAKE_PREFIX_PATH:+:$CMAKE_PREFIX_PATH}"
    '';
  };
}
