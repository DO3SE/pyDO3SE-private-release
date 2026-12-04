"""Test running a few lines of data to make sure multi year runs work."""

from pathlib import Path
import pytest
import warnings
import pandas as pd

from pyDO3SE.Output.OutputConfig import OutputOptions
from pyDO3SE import main
from pyDO3SE.main import MainOutput

from do3se_phenology.state import PhenologyStage, LeafPhenologyStage


def run_with_config(runid: str, project_dir: Path, config_file: str, input_file: str, **kwargs):
    project_paths = main.get_project_paths(project_dir)
    run_paths = main.get_run_paths(runid, project_paths, config_file, input_file)

    # Create output dir
    main.create_run_path_directories(run_paths)

    output_options = OutputOptions()
    plot_fields = ",".join(["f_SW", "f_phen", "leaf_f_phen", "fst", "pody", "pod0", "micro_O3", "par", "ts_c"])
    kwargs_all = {
        **dict(
            config_file=run_paths.config_path,
            data_file=run_paths.input_data_file_path,
            output_directory=run_paths.output_directory,
            base_config_file=project_paths.base_config_path,
            runid=runid,
            verbose=2,
            output_options=output_options,
            plot_fields=plot_fields,
        ),
        **kwargs,
    }
    with warnings.catch_warnings():
        out = main.single(**kwargs_all)
    return out


project_dir = Path("tests/key_processes/multi_year")

setups = [
    # runid, config_file, input_file, overrides
    # First test checks that having sowing after maturity works if using multi year data
    ["crossed_sowing_maturity", "crossed_sowing_maturity", "multi_year", dict()],
]


@pytest.fixture(scope="class")
def multi_year_test_run(request):
    request.cls.output = {}

    for runid, config_file, input_file, overrides in setups:
        out = run_with_config(
            runid=runid,
            project_dir=project_dir,
            config_file=config_file,
            input_file=input_file,
            **overrides,
        )

        final_state, output_logs, final_config, initial_state, external_state = out
        request.cls.output[runid] = {}
        request.cls.output[runid]["out"] = out
        request.cls.output[runid]["hourly_output"] = pd.DataFrame(output_logs)


# def test_multi_year_run():
#     out = run_with_config(
#         runid="multi_year",
#         project_dir=project_dir,
#         config_file="multi_year",
#         input_file="multi_season",
#     )


# def test_run_alt():
#     out = run_with_config(
#         runid="alt",
#         project_dir=project_dir,
#         config_file="alt",
#         input_file="A_03",
#     )
#     final_state, output_logs, final_config, initial_state, external_state = out


@pytest.mark.usefixtures("multi_year_test_run")
class TestRunAndCompare:
    output: dict[str, dict[str, MainOutput | pd.DataFrame]]

    def test_preruns_run_without_error(self):
        pass

    @pytest.mark.parametrize("runid", ["crossed_sowing_maturity"])
    def test_should_calculate_dd_correctly(self, runid):
        hourly_output = self.output[runid]["hourly_output"]
        dd = hourly_output["dd"].values
        final_state, output_logs, final_config, initial_state, external_state = self.output[runid][
            "out"
        ]
        assert dd[0] is not None
        assert dd[-1] is not None
        assert max(dd) > 0
        assert min(dd) < 365
        assert final_state.temporal.dd > 365

    @pytest.mark.parametrize("runid", ["crossed_sowing_maturity"])
    def test_should_not_increase_fphen_until_sowing(self, runid):
        hourly_output = self.output[runid]["hourly_output"]
        final_state, output_logs, final_config, initial_state, external_state = self.output[runid][
            "out"
        ]
        sowing_day = final_config.Land_Cover.parameters[0].phenology.key_dates.sowing
        assert sowing_day is not None
        assert sowing_day > 0

        f_phen = hourly_output["f_phen"].values
        dd = hourly_output["dd"]
        f_phen_before_sowing = [f_phen for d, f_phen in zip(dd, f_phen) if d < sowing_day]
        assert all([fp == 0 for fp in f_phen_before_sowing])

    @pytest.mark.parametrize("runid", ["crossed_sowing_maturity"])
    def test_should_calculate_fphen_correctly_at_sgs(self, runid):
        hourly_output = self.output[runid]["hourly_output"]
        final_state, output_logs, final_config, initial_state, external_state = self.output[runid][
            "out"
        ]

        f_phen = hourly_output["f_phen"].values
        SGS = final_config.Land_Cover.parameters[0].phenology.key_dates.sowing
        row_at_sgs = hourly_output[hourly_output["dd"] >= SGS].index[0]
        assert f_phen[row_at_sgs - 1] == 0
        assert f_phen[row_at_sgs] > 0

    @pytest.mark.parametrize("runid", ["crossed_sowing_maturity"])
    def test_should_calculate_leaf_f_phen_correctly(self, runid):
        hourly_output = self.output[runid]["hourly_output"]
        leaf_f_phen = hourly_output["leaf_f_phen"].values
        assert leaf_f_phen[0] is not None
        assert leaf_f_phen[-1] is not None
        assert all(f is not None for f in leaf_f_phen)
        assert max(leaf_f_phen) == 1
        assert min(leaf_f_phen) == 0
        assert leaf_f_phen[-1] == 0

    @pytest.mark.parametrize("runid", ["crossed_sowing_maturity"])
    def test_phenology_should_go_through_each_stage(self, runid):
        hourly_output = self.output[runid]["hourly_output"]
        phenology_stage = hourly_output["phenology_stage"].values
        assert phenology_stage[0] == PhenologyStage.NOT_SOWN
        assert phenology_stage[-1] == PhenologyStage.HARVEST
        assert set(phenology_stage) == set(
            [
                PhenologyStage.NOT_SOWN,
                # PhenologyStage.SOWN,
                PhenologyStage.EMERGED,
                # ASTART not implemented in plant phenology stage
                # PhenologyStage.ASTART,
                PhenologyStage.HARVEST,
            ]
        )

    @pytest.mark.parametrize("runid", ["crossed_sowing_maturity"])
    def test_leaf_phenology_should_go_through_each_stage(self, runid):
        hourly_output = self.output[runid]["hourly_output"]
        phenology_stage = hourly_output["leaf_phenology_stage"].values
        assert set(phenology_stage) == set(
            [
                LeafPhenologyStage.NOT_EMERGED,
                LeafPhenologyStage.GROWING,
                LeafPhenologyStage.MATURE,  # Not getting this
                LeafPhenologyStage.SENESCENCE,
                LeafPhenologyStage.FULLY_SENESED,  # Not getting this
            ]
        )

    @pytest.mark.parametrize("runid", ["crossed_sowing_maturity"])
    def test_fst_should_increase_above_zero(self, runid):
        hourly_output = self.output[runid]["hourly_output"]
        fst = hourly_output["fst_canopy"].values
        assert fst[0] is not None
        assert fst[-1] is not None
        assert all(f is not None for f in fst)
        assert max(fst) > 0
        assert min(fst) == 0

    @pytest.mark.parametrize("runid", ["crossed_sowing_maturity"])
    def test_should_calculate_pody_correctly(self, runid):
        hourly_output = self.output[runid]["hourly_output"]
        pody = hourly_output["pody"].values
        assert pody[0] is not None
        assert pody[-1] is not None
        assert all(p is not None for p in pody)
        assert max(pody) > 0
        assert min(pody) == 0
        assert pody[-1] > 0

    @pytest.mark.parametrize("runid", ["crossed_sowing_maturity"])
    def test_should_calculate_aot40_correctly(self, runid):
        hourly_output = self.output[runid]["hourly_output"]
        aot40 = hourly_output["aot40"].values
        assert aot40[0] is not None
        assert aot40[-1] is not None
        assert all(a is not None for a in aot40)
        assert max(aot40) > 0
        assert min(aot40) == 0
        assert aot40[-1] > 0

    @pytest.mark.parametrize("runid", ["crossed_sowing_maturity"])
    def test_should_calculate_w126_correctly(self, runid):
        hourly_output = self.output[runid]["hourly_output"]
        w126 = hourly_output["W126"].values
        w126_acc = hourly_output["W126_acc"].values
        assert w126[0] is not None
        assert w126[-1] is not None
        assert all(w is not None for w in w126)
        assert max(w126) > 0
        assert min(w126) == 0

        assert w126_acc[0] is not None
        assert w126_acc[-1] is not None
        assert all(w is not None for w in w126_acc)
        assert max(w126_acc) == w126_acc[-1] > 0
        assert min(w126_acc) == w126_acc[0] == 0
