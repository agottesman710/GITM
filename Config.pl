#!/usr/bin/perl -i
#  Copyright (C) 2002 Regents of the University of Michigan, portions used with permission 
#  For more information, see http://csem.engin.umich.edu/tools/swmf
use strict;

our $Component       = 'UA';
our $Code            = 'GITM';
our $MakefileDefOrig = 'srcMake/Makefile.def';
our @Arguments       = @ARGV;

my $config     = "./share/Scripts/Config.pl";
my $IsCompGitm = 0; # Is this code an SWMF component?
if(-f "../../$config"){
    # This is an indication of component mode:
    require "../../$config";
    $IsCompGitm = 1;
}elsif(-f $config){    
    # This is an indication of stand-alone mode:
    require $config;
}else{
    die("GITM cannot find $config!");
}

# These are inherited from $config
our %Remaining;   # Arguments not handled by share/Scripts/Config.pl
our $Show;
our $Help;
our $ERROR;
our $WARNING;
our $NewGridSize;
our $ShowGridSize;
our $Install;
our $Compiler;
our $OS;

&print_help if $Help;

# src/Makefile (needs fixing for Linux/ifort compiler)
my $SrcMakefile     = "src/Makefile";

# Grid size variables. The cells per block are set only in BATL's size file
# (nI, nJ, nK = nAlts, nLons, nLats); src/ModSize.f90 takes them from there
# and holds the default number of blocks per processor (nBlocksMax).
my $NameGridFile="src/ModSize.f90";          # nBlocksMax
my $NameGridOrig="src/ModSize.f90.orig";
my $NameBatlSizeFile="srcUABATL/BATL_size.f90"; # cells per block
my $NameBatlSizeOrig="srcUABATL/BATL_size_orig.f90";
my $GridSize;
my ($nLon, $nLat, $nAlt, $MaxBlock);
my $IsOldModSize = 0; # src/ModSize.f90 from before BATL_size.f90 held the size

# Planet variables
my $ModPlanet = "ModPlanet.f90";
my $Planet = "Earth"; #set earth to default
my $PlanetOrig;

my $NoFlush;

&get_settings;

$Planet = "Earth" if $Install; # Default planet
$NoFlush = 0;

foreach (@Arguments){
    if(/^-LV-426$/i)          {$Planet="LV-426";               next};
    if(/^-Titan$/i)           {$Planet="Titan";                next};
    if(/^-mars$/i)            {$Planet="Mars";                 next};
    if(/^-venus$/i)           {$Planet="Venus";                next};
    if(/^-earth$/i)           {$Planet="Earth";                next};
    if(/^-noflush$/i)         {$NoFlush=1     ;                next};
    if(/^-s$/)                {$Show=1;                        next};

    warn "WARNING: Unknown flag $_\n" if $Remaining{$_};
}

# Git clone electrodynamics first!
# (this section will be replaced when GITM switches to the SWMF's share/)
if ($Install and not $IsCompGitm){
    # Get the new electrodynamics library!

    # Check if the above ran successfully
    if( not -d "ext/Electrodynamics"){

        my $command = "git clone git\@github.com:GITMCode/Electrodynamics.git ext/Electrodynamics";
        print "Attempting to clone GITMCode/Electrodynamics with ssh:\n\t> $command\n";
        my $exit_status = `$command`;
        # If this fails, the script will *not* crash. Check if it was successful:
        if ( -d "ext/Electrodynamics" ) {
            print "Electrodynamics was cloned successfully!\n";
        } else {
            warn "git clone with SSH failed. Trying HTTPS...\n";
            &shell_command("git clone https://github.com/GITMCode/Electrodynamics.git ext/Electrodynamics");
            # If this fails, the script will exit with an error message
        }
    } else {
        print "ext/Electrodynamics already exists.\n";
        my $command = "git -C ext/Electrodynamics pull";
        my $exit_status = `$command`;
        if (!$exit_status){
             print "\next/Electrodynamics could not be updated.\n";
             print "==> You may wish to 'git pull' from ext/Electrodynamics manually\n";
             print "Continuing config...\n"
        }
    }
    my $command = "touch ext/Electrodynamics/src/Makefile.DEPEND";
    print "creating DEPEND file in electrodynamics:\n\t $command\n";
    my $exit_status = `$command`;

    # Write Makefile.local for ext/* libraries so they can find GITM's build
    # config: Makefile.dirs for paths, Makefile.conf for compiler rules
    my $GitMDir = `pwd`; chomp $GitMDir;
    open(my $fh, ">", "ext/Electrodynamics/build/Makefile.local")
        or die "Cannot write ext/Electrodynamics/build/Makefile.local: $!";
    print $fh "DIRSFILE := $GitMDir/Makefile.def\n";
    print $fh "BUILDDIR  := $GitMDir\n";
    close($fh);
    print "Created ext/Electrodynamics/build/Makefile.local\n";
}

&modify_utilities if $NoFlush;

&install_code if $Install;

&set_grid_size if $NewGridSize and $NewGridSize ne $GridSize;

&set_planet if $Planet and $Planet ne $PlanetOrig;

# Create the size files that are missing (with the current values), and
# move an old ModSize.f90 (it set the block size itself) to BATL_size.f90
if($IsOldModSize and not ($NewGridSize and $NewGridSize ne $GridSize)){
    print "Moving the block size $nLon,$nLat,$nAlt from $NameGridFile to $NameBatlSizeFile\n";
    &set_batl_size;
    &set_max_block;
}
&set_batl_size unless -f $NameBatlSizeFile;
&set_max_block unless -f $NameGridFile;

# GITM's settings (block size), then the general ones (show_settings_ exits)
&show_settings if $Show;
&show_settings_ if $Show;

print "Config.pl -g=$GridSize\n" if $ShowGridSize and not $Show;

exit 0;

############################################################################
sub modify_utilities{

    my $IsDone;
    my $DoWrite;
    my $line;

    print "Altering ModUtilities.f90!\n";

    system "mv share/Library/src/ModUtilities.F90 share/Library/src/ModUtilities.orig.F90";

    open(OUTFILE,">share/Library/src/ModUtilities.f90");
    open(INFILE, "<share/Library/src/ModUtilities.orig.F90");

    while(<INFILE>) {

	if (/subroutine flush_unit/) {
	    print OUTFILE $_;
	    $IsDone = 0;
	    $DoWrite = 1;
	    while (!$IsDone) {
		$line = <INFILE>;
		$DoWrite = 0 if ($line =~ /ifdef/);
		print OUTFILE $line if ($DoWrite);
		$DoWrite = 1 if ($line =~ /endif/);
		$IsDone = 1 if ($line =~ /end subroutine/);
	    }
	} else {
	    print OUTFILE $_;
	}
    }

    close(OUTFILE);
    close(INFILE);

}

############################################################################
sub get_settings{

    # Cells per block from BATL's size file (the template if not created yet)
    my $File = -f $NameBatlSizeFile ? $NameBatlSizeFile : $NameBatlSizeOrig;
    open(FILE,$File) or die "$ERROR could not open $File\n";
    while(<FILE>){
	next if /^\s*!/; # skip commented out lines
	($nAlt, $nLon, $nLat) = ($1, $2, $3)
	    if /\bnI\s*=\s*(\d+)\s*,\s*nJ\s*=\s*(\d+)\s*,\s*nK\s*=\s*(\d+)/;
    }
    close FILE;
    die "$ERROR could not read nI, nJ, nK from $File\n" unless length($nLat);

    # Default number of blocks per processor from ModSize
    $File = -f $NameGridFile ? $NameGridFile : $NameGridOrig;
    open(FILE,$File) or die "$ERROR could not open $File\n";
    while(<FILE>){
	next if /^\s*!/; # skip commented out lines
	$MaxBlock=$1     if /\bnBlocksMax\s*=\s*(\d+)/i;
    }
    close FILE;
    die "$ERROR could not read nBlocksMax from $File\n" unless length($MaxBlock);

    # A ModSize.f90 written before the block size moved to BATL_size.f90
    # sets nLons, nLats and nAlts itself: those are the sizes last chosen
    # with -g, so they replace whatever BATL_size.f90 holds (see migration)
    if(-f $NameGridFile){
	open(FILE,$NameGridFile) or die "$ERROR could not open $NameGridFile\n";
	my ($n1, $n2, $n3);
	while(<FILE>){
	    next if /^\s*!/;
	    $n1=$1 if /^\s*integer\s*,\s*parameter\s*::\s*nLons\s*=\s*(\d+)/i;
	    $n2=$1 if /^\s*integer\s*,\s*parameter\s*::\s*nLats\s*=\s*(\d+)/i;
	    $n3=$1 if /^\s*integer\s*,\s*parameter\s*::\s*nAlts\s*=\s*(\d+)/i;
	}
	close FILE;
	if(length($n1) and length($n2) and length($n3)){
	    ($nLon, $nLat, $nAlt) = ($n1, $n2, $n3);
	    $IsOldModSize = 1;
	}
    }

    $GridSize = "$nLon,$nLat,$nAlt,$MaxBlock";

    # Get the current planet
    if(-l "src/$ModPlanet"){
        my $link = `ls -l src/$ModPlanet`;
	$link =~ /Mod(\w+)\.f90$/ or 
	    warn "GITM2/config: Could not find planet in $link";
        $PlanetOrig = $1;
    }
}

#############################################################################

sub install_code{

    # Import the file copy function to avoid calls to system.
    use File::Copy;
    
    return unless $Compiler =~ /ifort/ and $OS =~ /Linux/;
    # Unfix object list for Linux/ifort compiler (this is not kosher)
    @ARGV = ($SrcMakefile);
    while (<>){
	s/-lSHARE.*ModIons.o/-lSHARE/;
	print;
    }

}

#############################################################################

sub set_grid_size{

    $GridSize = $NewGridSize;

    if($GridSize=~/^\d+,\d+,\d+,\d+$/){
	($nLon, $nLat, $nAlt, $MaxBlock)= split(',', $GridSize);
    }elsif($GridSize){
	die "$ERROR -g=$GridSize should be 4 integers separated with commas\n";
    }

    if($MaxBlock and $MaxBlock !~ /^\d+$/){
	die "$ERROR -b=$MaxBlock should be a positive integer\n";
    }

    &set_batl_size;
    &set_max_block;
}

############################################################################

sub set_max_block{

    # ModSize.f90 holds the default number of blocks per processor. A
    # ModSize.f90 from before the size moved to BATL_size.f90 (it set
    # nLons, nLats and nAlts itself) is replaced by the template.
    my $IsCurrent = 0;
    if(-f $NameGridFile){
	open(my $fh, $NameGridFile) or die "$ERROR could not open $NameGridFile\n";
	while(<$fh>){ $IsCurrent = 1 if /^\s*use UABATL_size/i }
	close $fh;
    }
    print "Writing nBlocksMax=$MaxBlock into $NameGridFile\n";
    my $File = $IsCurrent ? $NameGridFile : $NameGridOrig;
    open(my $in, $File) or die "$ERROR could not open $File\n";
    my @Lines = <$in>;
    close $in;
    open(my $out, ">", $NameGridFile) or die "$ERROR could not write $NameGridFile\n";
    foreach (@Lines){
	s/\b(nBlocksMax\s*=[^\d]*)(\d+)/$1$MaxBlock/i unless /^\s*!/;
	print $out $_;
    }
    close $out;
}

############################################################################

sub set_batl_size{

    # BATL index order is (alt, lon, lat): nI=nAlts, nJ=nLons, nK=nLats, nG=2.
    # 1D GITM (nLons=nLats=1) is 1D BATL along the first (altitude) index.
    die "$ERROR nLons and nLats must both be 1 (1D) or both be > 1\n"
	if ($nLon == 1) != ($nLat == 1);
    if($nLon > 1){
	# BATL refines a block into halves: odd sizes work for a grid that is
	# not refined (GITM stops if AMR is requested)
	warn "$WARNING nLons=$nLon or nLats=$nLat is odd: the grid cannot be refined (AMR)\n"
	    if $nLon % 2 or $nLat % 2;
	die "$ERROR nAlts=$nAlt must be at least 4\n" if $nAlt < 4;
    }
    print "Writing block size nI,nJ,nK=nAlts,nLons,nLats=$nAlt,$nLon,$nLat into $NameBatlSizeFile\n";
    open(my $in, $NameBatlSizeOrig) or die "$ERROR could not open $NameBatlSizeOrig\n";
    open(my $out, ">", $NameBatlSizeFile) or die "$ERROR could not write $NameBatlSizeFile\n";
    while(<$in>){
	s/\b(nI\s*=\s*)\d+(\s*,\s*nJ\s*=\s*)\d+(\s*,\s*nK\s*=\s*)\d+/$1$nAlt$2$nLon$3$nLat/;
	s/\b(nG\s*=\s*)\d+/${1}2/;
	print $out $_;
    }
    close $in; close $out;
}

############################################################################

sub set_planet{

    die "$ERROR GITM on BATL supports Earth only; $Planet is not maintained.\n"
	unless $Planet eq 'Earth';

    $PlanetOrig = $Planet;

    chdir "src" or die "Could not change directory to src\n";

    print "Configuring GITM for $Planet!!\n"; 

    &shell_command("rm -f ModPlanet.f90 ModPlanet.o planet.f90");
    &shell_command("ln -s Mod$Planet.f90 ModPlanet.f90");
    &shell_command("ln -s $Planet.f90 planet.f90");

    my $file;
    foreach $file (glob("*.$Planet.f90")) {
	$file =~ /(.*)\.$Planet\.f90/;
	my $name = $1;
	unlink "$name.f90";
	&shell_command("ln -s $name.$Planet.f90 $name.f90");
    }

    chdir "..";

    &shell_command("cd srcData ; cp $Planet/UAM.in.$Planet UAM.in");

    # Planet defaults only when no explicit -g was given
    if($NewGridSize){
          # keep the grid set by -g
    }elsif($Planet eq 'Earth'){
          $nLon = 8;
          $nLat = 8;
          $nAlt = 50;
          $MaxBlock = 4;
    }elsif($Planet eq 'LV-426'){
          $nLon = 9;
          $nLat = 9;
          $nAlt = 100;
          $MaxBlock = 1;
    }elsif($Planet eq 'Mars'){
          $nLon = 9;
          $nLat = 9;
          $nAlt = 120;
          $MaxBlock = 4;
    } elsif($Planet eq 'Titan'){
          $nLon = 2;
          $nLat = 2;
          $nAlt = 100;
          $MaxBlock = 4;
    } elsif($Planet eq 'Venus'){
          $nLon = 9;
          $nLat = 9;
          $nAlt = 50;
          $MaxBlock = 1;
    }

    @ARGV = ($NameGridFile);
    while(<>){
	if(/^\s*!/){print; next} # Skip commented out lines
	s/\b(nLons\s*=[^\d]*)(\d+)/$1$nLon/i;
	s/\b(nLats\s*=[^\d]*)(\d+)/$1$nLat/i;
	s/\b(nAlts\s*=[^\d]*)(\d+)/$1$nAlt/i;
	s/\b(nBlocksMax\s*=[^\d]*)(\d+)/$1$MaxBlock/i;
	print;
    }
}

############################################################################

sub show_settings{

    print "Number of cells in a block: nLon=$nLon, nLat=$nLat, nAlt=$nAlt ($NameBatlSizeFile)\n";
    print "Max. number of blocks     : MaxBlock=$MaxBlock ($NameGridFile, #GRIDBLOCK in UAM.in overrides it)\n";
    print "Planet=$PlanetOrig\n";
}

############################################################################

sub print_help{
    print "Additional options for GITM/Config.pl:

-Titan      Configure GITM for Titan. This flag is case insensitive.

-Mars       Configure GITM for Mars. This flag is case insensitive.

-LV-426     Configure GITM for Testing. This flag is case insensitive.

-Earth      Configure GITM for Earth. This flag is case insensitive.

-s          Show current planet.

Additional examples for GITM/Config.pl:

Install for Titan:

    Config.pl -install -Titan

Install for Mars:

    Config.pl -install -Mars

Reconfigure GITM for Earth:

    Config.pl -Earth

Set grid to nLon=36, nLat=36, nAlt=50 and the number of blocks to 16:

    Config.pl -g=36,36,50,16

Show settings for UA/GITM:

    Config.pl -s
 ";
    exit 0;
}
