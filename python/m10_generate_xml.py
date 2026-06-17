#!/usr/bin/env python3
"""m10_generate_xml.py — Generate BEAST2 XML files for BSP analysis."""
import sys
import os
from Bio import SeqIO, AlignIO
from Bio.Align import MultipleSeqAlignment

bsp_dir        = sys.argv[1]
clock_rate_min = float(sys.argv[2])
clock_rate_max = float(sys.argv[3])
species        = sys.argv[4] if len(sys.argv) > 4 else "Unknown species"

def make_beast2_xml(fasta_path, run_name, out_xml, clock_rate_min, clock_rate_max, species):
    """Generate BEAST2 XML for BSP with:
    - HKY+G substitution model
    - Uncorrelated lognormal relaxed clock
    - Uniform clock rate prior parameterised from args
    - Bayesian Skyline coalescent (10 groups)
    - 300M chain, sampled every 15000
    """
    records = list(SeqIO.parse(fasta_path, 'fasta'))
    n_seq   = len(records)
    aln_len = len(records[0].seq)

    # Bayesian Skyline groups: min(10, n_seq-1)
    n_groups = min(10, max(2, n_seq - 1))

    # Format sequence data block
    seq_lines = '\n'.join(
        f'                    <sequence id="seq_{i}_{r.id}" taxon="{r.id}" '
        f'totalcount="4" value="{str(r.seq)}"/>'
        for i, r in enumerate(records)
    )

    taxa_lines = '\n'.join(
        f'            <taxon id="{r.id}" spec="Taxon"/>'
        for r in records
    )

    xml = f"""<?xml version="1.0" encoding="UTF-8" standalone="no"?>
<beast beautitemplate="Standard" beautistatus="" namespace="beast.core:beast.evolution.alignment:beast.evolution.tree.coalescent:beast.core.util:beast.evolution.nuc:beast.evolution.operators:beast.evolution.sitemodel:beast.evolution.substitutionmodel:beast.evolution.likelihood" required="" version="2.6">

    <!-- BEAST2 BSP XML for {run_name} -->
    <!-- Species: {species} -->
    <!-- {n_seq} sequences, {aln_len} bp CYTB -->
    <!-- Relaxed clock, HKY+G, Bayesian Skyline coalescent -->
    <!-- Clock rate prior: Uniform(0.005, 0.02) subs/site/Myr -->

    <data id="{run_name}" dataType="nucleotide" name="alignment">
{seq_lines}
    </data>

    <map name="Uniform">beast.math.distributions.Uniform</map>
    <map name="Exponential">beast.math.distributions.Exponential</map>
    <map name="LogNormal">beast.math.distributions.LogNormalDistributionModel</map>
    <map name="Normal">beast.math.distributions.Normal</map>
    <map name="Beta">beast.math.distributions.Beta</map>
    <map name="Gamma">beast.math.distributions.Gamma</map>
    <map name="LaplaceDistribution">beast.math.distributions.LaplaceDistribution</map>
    <map name="prior">beast.math.distributions.Prior</map>
    <map name="InverseGamma">beast.math.distributions.InverseGamma</map>
    <map name="OneOnX">beast.math.distributions.OneOnX</map>

    <run id="mcmc" spec="MCMC" chainLength="300000000">
        <state id="state" storeEvery="15000">

            <!-- Tree -->
            <tree id="Tree.t:{run_name}" name="stateNode">
                <taxonset id="TaxonSet.{run_name}" spec="TaxonSet">
{taxa_lines}
                </taxonset>
            </tree>

            <!-- Bayesian Skyline population sizes -->
            <parameter id="bPopSizes.t:{run_name}" spec="parameter.RealParameter"
                       dimension="{n_groups}" lower="0.0" name="stateNode" value="1.0"/>
            <parameter id="bGroupSizes.t:{run_name}" spec="parameter.IntegerParameter"
                       dimension="{n_groups}" lower="1" name="stateNode" value="1"/>

            <!-- HKY parameters -->
            <parameter id="kappa.s:{run_name}" lower="0.0" name="stateNode" value="2.0"/>
            <parameter id="freqParameter.s:{run_name}" dimension="4" lower="0.0"
                       name="stateNode" upper="1.0" value="0.25"/>

            <!-- Gamma shape -->
            <parameter id="gammaShape.s:{run_name}" name="stateNode" value="0.5"/>

            <!-- Clock rate: uniform prior 0.005-0.02 subs/site/Myr -->
            <parameter id="ucldMean.c:{run_name}" lower="{clock_rate_min}" upper="{clock_rate_max}"
                       name="stateNode" value="0.01"/>
            <parameter id="ucldStdev.c:{run_name}" lower="0.0" name="stateNode"
                       upper="5.0" value="0.5"/>
            <parameter id="rateCategories.c:{run_name}" spec="parameter.IntegerParameter"
                       dimension="{2*n_seq - 2}" lower="1" name="stateNode" value="1"/>

        </state>

        <!-- Initialiser -->
        <init id="RandomTree.t:{run_name}"
              spec="beast.evolution.tree.RandomTree"
              estimate="false"
              initial="@Tree.t:{run_name}"
              taxa="@{run_name}">
            <populationModel id="ConstantPopulation.t:{run_name}"
                             spec="beast.evolution.tree.coalescent.ConstantPopulation">
                <parameter id="randomPopSize.t:{run_name}" name="popSize" value="1.0"/>
            </populationModel>
        </init>

        <!-- Posterior -->
        <distribution id="posterior" spec="util.CompoundDistribution">

            <distribution id="prior" spec="util.CompoundDistribution">

                <!-- Bayesian Skyline prior -->
                <distribution id="BayesianSkyline.t:{run_name}"
                              spec="beast.evolution.tree.coalescent.BayesianSkyline"
                              groupSizes="@bGroupSizes.t:{run_name}"
                              popSizes="@bPopSizes.t:{run_name}">
                    <treeIntervals id="TreeIntervals.t:{run_name}"
                                   spec="beast.evolution.tree.coalescent.TreeIntervals"
                                   tree="@Tree.t:{run_name}"/>
                </distribution>

                <!-- Clock rate prior: Uniform(0.005, 0.02) -->
                <prior id="ucldMeanPrior.c:{run_name}" name="distribution"
                       x="@ucldMean.c:{run_name}">
                    <Uniform lower="{clock_rate_min}" upper="{clock_rate_max}" name="distr"/>
                </prior>

                <!-- ucldStdev prior: Exponential(mean=0.3333) -->
                <prior id="ucldStdevPrior.c:{run_name}" name="distribution"
                       x="@ucldStdev.c:{run_name}">
                    <Exponential mean="0.3333" name="distr"/>
                </prior>

                <!-- kappa prior -->
                <prior id="KappaPrior.s:{run_name}" name="distribution"
                       x="@kappa.s:{run_name}">
                    <LogNormal M="1.0" S="1.25" name="distr"/>
                </prior>

                <!-- Gamma shape prior -->
                <prior id="GammaShapePrior.s:{run_name}" name="distribution"
                       x="@gammaShape.s:{run_name}">
                    <Exponential mean="0.5" name="distr"/>
                </prior>

                <!-- Population size prior: 1/x -->
                <prior id="popSizesPrior.t:{run_name}" name="distribution"
                       x="@bPopSizes.t:{run_name}">
                    <OneOnX name="distr"/>
                </prior>

            </distribution>

            <!-- Likelihood -->
            <distribution id="likelihood" spec="util.CompoundDistribution"
                          useThreads="true">
                <distribution id="treeLikelihood.{run_name}"
                              spec="ThreadedTreeLikelihood"
                              data="@{run_name}" tree="@Tree.t:{run_name}">

                    <!-- HKY+G site model -->
                    <siteModel id="SiteModel.s:{run_name}" spec="SiteModel"
                               gammaCategoryCount="4">
                        <parameter id="mutationRate.s:{run_name}" estimate="false"
                                   name="mutationRate" value="1.0"/>
                        <parameter id="proportionInvariant.s:{run_name}" estimate="false"
                                   lower="0.0" name="proportionInvariant"
                                   upper="1.0" value="0.0"/>
                        <substModel id="hky.s:{run_name}" spec="HKY"
                                    kappa="@kappa.s:{run_name}">
                            <frequencies id="estimatedFreqs.s:{run_name}"
                                         spec="Frequencies"
                                         frequencies="@freqParameter.s:{run_name}"/>
                        </substModel>
                        <shape idref="gammaShape.s:{run_name}"/>
                    </siteModel>

                    <!-- Relaxed clock -->
                    <branchRateModel id="RelaxedClock.c:{run_name}"
                                     spec="beast.evolution.branchratemodel.UCRelaxedClockModel"
                                     rateCategories="@rateCategories.c:{run_name}"
                                     clock.rate="@ucldMean.c:{run_name}"
                                     tree="@Tree.t:{run_name}">
                        <LogNormal id="LogNormalDistributionModel.c:{run_name}"
                                   name="distr" M="0.0"
                                   S="@ucldStdev.c:{run_name}"
                                   meanInRealSpace="false"/>
                    </branchRateModel>

                </distribution>
            </distribution>
        </distribution>

        <!-- ── Operators ──────────────────────────────────────────────── -->

        <!-- Tree operators -->
        <operator id="CoalescentExchangeNarrow.t:{run_name}"
                  spec="Exchange" tree="@Tree.t:{run_name}" weight="15.0"/>
        <operator id="CoalescentExchangeWide.t:{run_name}"
                  spec="Exchange" isNarrow="false" tree="@Tree.t:{run_name}"
                  weight="3.0"/>
        <operator id="CoalescentTreeScaler.t:{run_name}"
                  spec="ScaleOperator" scaleFactor="0.5" tree="@Tree.t:{run_name}"
                  weight="3.0"/>
        <operator id="CoalescentTreeRootScaler.t:{run_name}"
                  spec="ScaleOperator" rootOnly="true" scaleFactor="0.5"
                  tree="@Tree.t:{run_name}" weight="3.0"/>
        <operator id="CoalescentUniformOperator.t:{run_name}"
                  spec="Uniform" tree="@Tree.t:{run_name}" weight="30.0"/>
        <operator id="CoalescentSubtreeSlide.t:{run_name}"
                  spec="SubtreeSlide" tree="@Tree.t:{run_name}" weight="15.0"/>
        <operator id="CoalescentWilsonBalding.t:{run_name}"
                  spec="WilsonBalding" tree="@Tree.t:{run_name}" weight="3.0"/>

        <!-- BSP operators -->
        <operator id="popSizesScaler.t:{run_name}"
                  spec="ScaleOperator" parameter="@bPopSizes.t:{run_name}"
                  scaleFactor="0.75" weight="15.0"/>
        <operator id="groupSizesDelta.t:{run_name}"
                  spec="DeltaExchangeOperator"
                  intparameter="@bGroupSizes.t:{run_name}"
                  delta="1" weight="5.0"/>

        <!-- HKY operators -->
        <operator id="KappaScaler.s:{run_name}"
                  spec="ScaleOperator" parameter="@kappa.s:{run_name}"
                  scaleFactor="0.5" weight="0.1"/>
        <operator id="FrequenciesExchanger.s:{run_name}"
                  spec="DeltaExchangeOperator" delta="0.01"
                  parameter="@freqParameter.s:{run_name}" weight="0.1"/>
        <operator id="gammaShapeScaler.s:{run_name}"
                  spec="ScaleOperator" parameter="@gammaShape.s:{run_name}"
                  scaleFactor="0.5" weight="0.1"/>

        <!-- Relaxed clock operators -->
        <operator id="ucldMeanScaler.c:{run_name}"
                  spec="ScaleOperator" parameter="@ucldMean.c:{run_name}"
                  scaleFactor="0.5" weight="1.0"/>
        <operator id="ucldStdevScaler.c:{run_name}"
                  spec="ScaleOperator" parameter="@ucldStdev.c:{run_name}"
                  scaleFactor="0.5" weight="3.0"/>
        <operator id="rateCategoriesRandomWalk.c:{run_name}"
                  spec="IntRandomWalkOperator"
                  parameter="@rateCategories.c:{run_name}"
                  windowSize="1" weight="10.0"/>
        <operator id="rateCategoriesSwapOperator.c:{run_name}"
                  spec="SwapOperator"
                  intparameter="@rateCategories.c:{run_name}" weight="10.0"/>
        <operator id="rateCategoriesUniformOperator.c:{run_name}"
                  spec="UniformOperator"
                  parameter="@rateCategories.c:{run_name}" weight="10.0"/>

        <!-- ── Loggers ─────────────────────────────────────────────────── -->

        <logger id="tracelog" fileName="{run_name}.log" logEvery="15000"
                model="@posterior" sanitiseHeaders="true" sort="smart">
            <log idref="posterior"/>
            <log idref="likelihood"/>
            <log idref="prior"/>
            <log idref="treeLikelihood.{run_name}"/>
            <log idref="BayesianSkyline.t:{run_name}"/>
            <log idref="ucldMean.c:{run_name}"/>
            <log idref="ucldStdev.c:{run_name}"/>
            <log idref="kappa.s:{run_name}"/>
            <log idref="gammaShape.s:{run_name}"/>
            <log idref="freqParameter.s:{run_name}"/>
            <log idref="bPopSizes.t:{run_name}"/>
            <log idref="bGroupSizes.t:{run_name}"/>
            <log id="TreeHeight.t:{run_name}" spec="beast.evolution.tree.TreeHeightLogger"
                 tree="@Tree.t:{run_name}"/>
            <log idref="TreeHeight.t:{run_name}"/>
        </logger>

        <logger id="treelog" fileName="{run_name}.trees" logEvery="15000"
                mode="tree">
            <log id="treeWithMetaDataLogger.t:{run_name}"
                 spec="beast.evolution.tree.TreeWithMetaDataLogger"
                 tree="@Tree.t:{run_name}"/>
        </logger>

        <logger id="screenlog" logEvery="100000">
            <log idref="posterior"/>
            <log idref="likelihood"/>
            <log idref="prior"/>
            <log id="ESS.0" spec="util.ESS" arg="@posterior" name="log"/>
        </logger>

    </run>
</beast>
"""
    with open(out_xml, 'w') as f:
        f.write(xml)
    print(f"  Written: {out_xml} ({n_seq} sequences, {aln_len} bp, {n_groups} BSP groups)")

# Generate XML for each population + combined
for fa in sorted(os.listdir(bsp_dir)):
    if not fa.endswith('.fa'):
        continue
    label    = fa.replace('CYTB_', '').replace('.fa', '')
    run_name = f"BSP_{label}"
    out_xml  = os.path.join(bsp_dir, f"{run_name}.xml")
    make_beast2_xml(os.path.join(bsp_dir, fa), run_name, out_xml, clock_rate_min, clock_rate_max, species)

print("All XML files generated.")
