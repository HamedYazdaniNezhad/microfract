/*
 * MwFibreFracture.java
 * Microwave heating of one carbon fibre in epoxy, and the geometry and materials of the two
 * debonding cells, for COMSOL Multiphysics 6.x
 * (AC/DC or RF, Heat Transfer, Structural Mechanics, Nonlinear Structural Materials).
 *
 * Written against the COMSOL Java API and NOT yet run in COMSOL. The cohesive interfaces are added
 * in the desktop as described in COMSOL_guide.md.
 *
 * Use: File > Open > MwFibreFracture.java (or: comsol compile MwFibreFracture.java, then open the class).
 */
import com.comsol.model.*;
import com.comsol.model.util.*;

public class MwFibreFracture {

  /* fibre centres of the cross-section cell, micrometres (same packing as the open solver) */
  static final double[][] CENTRES = {
    {5.2483, 6.2683},
    {28.3881, 21.3589},
    {4.4342, 13.8605},
    {20.1071, 8.6840},
    {27.6328, 4.2532},
    {16.1790, 17.5533},
    {21.0737, 23.4853},
    {31.5752, 35.7507},
    {13.5126, 24.7635},
    {23.6055, 15.4498},
    {4.1149, 35.8867},
    {11.6422, 11.3765},
    {35.9000, 20.1820},
    {18.3877, 30.6186},
    {4.1730, 28.2663},
    {13.9459, 4.1237},
    {23.8818, 35.8766},
    {6.7815, 21.1199},
    {11.0335, 32.6946},
    {30.1113, 11.4541},
    {34.1999, 28.5038},
    {26.5853, 28.7673}
  };

  public static Model run() {
    Model model = ModelUtil.create("Model");

    model.param().set("f0", "2.45[GHz]", "microwave frequency");
    model.param().set("E0", "11[kV/m]", "applied field amplitude along the fibre");
    model.param().set("a", "3.5[um]", "fibre radius");
    model.param().set("hf", "1.5[mm]", "fibre half length");
    model.param().set("Rd", "3*hf", "outer radius and height of the field domain");
    model.param().set("sig_f", "6.3e4[S/m]", "fibre conductivity, T700S");
    model.param().set("er_m", "4.25", "resin permittivity");
    model.param().set("ei_m", "0.05", "resin loss factor");
    model.param().set("T0", "25[degC]", "start temperature");
    model.param().set("Tc", "25[degC]", "uniform temperature of the debonding cells (sweep this)");
    model.param().set("Tg", "87[degC]", "glass transition");
    model.param().set("wT", "5[K]", "transition width");
    model.param().set("Tsf", "80[degC]", "stress free (cure) temperature, assumed");
    model.param().set("Eg", "3.0[GPa]", "glassy modulus");
    model.param().set("Er", "30[MPa]", "rubbery modulus");
    model.param().set("sf", "1/(1+exp((Tc-Tg)/wT))", "glassy fraction");
    model.param().set("Em", "Er+(Eg-Er)*sf", "resin modulus at Tc");
    model.param().set("num", "0.48+(0.35-0.48)*sf", "resin Poisson ratio at Tc");
    model.param().set("alm",
        "(75e-6[1/K]*(Tc-Tsf)+105e-6[1/K]*wT*(log(1+exp((Tc-Tg)/wT))-log(1+exp((Tsf-Tg)/wT))))/(Tc-Tsf)",
        "secant expansion coefficient of the resin between Tsf and Tc (Tc must differ from Tsf)");
    model.param().set("eps_x", "0", "applied macroscopic strain (sweep this)");

    fieldAndHeat(model);
    crossSection(model);
    fibreEnd(model);
    return model;
  }

  /* ------------------------------------------------------------ 1. field and heat */
  static void fieldAndHeat(Model model) {
    model.component().create("comp1", true);
    model.component("comp1").geom().create("geom1", 2);
    GeomSequence g = model.component("comp1").geom("geom1");
    g.axisymmetric(true);
    g.create("dom", "Rectangle");
    g.feature("dom").set("size", new String[]{"Rd", "Rd"});
    g.create("fib", "Rectangle");
    g.feature("fib").set("size", new String[]{"a", "hf"});
    g.feature("fib").set("selresult", true);
    g.run();
    String fib = "geom1_fib_dom";

    model.component("comp1").material().create("resin", "Common");
    Material m = model.component("comp1").material("resin");
    m.propertyGroup("def").set("electricconductivity", new String[]{"2*pi*f0*epsilon0_const*ei_m"});
    m.propertyGroup("def").set("relpermittivity", new String[]{"er_m"});
    m.propertyGroup("def").set("thermalconductivity", new String[]{"0.20[W/(m*K)]"});
    m.propertyGroup("def").set("density", "1200[kg/m^3]");
    m.propertyGroup("def").set("heatcapacity", "1000[J/(kg*K)]");
    model.component("comp1").material().create("cf", "Common");
    Material c = model.component("comp1").material("cf");
    c.selection().named(fib);
    c.propertyGroup("def").set("electricconductivity", new String[]{"sig_f"});
    c.propertyGroup("def").set("relpermittivity", new String[]{"1"});
    c.propertyGroup("def").set("thermalconductivity", new String[]{"9.4[W/(m*K)]"});
    c.propertyGroup("def").set("density", "1800[kg/m^3]");
    c.propertyGroup("def").set("heatcapacity", "752[J/(kg*K)]");

    /* boundaries picked by position: z = 0 (mid plane of the fibre) and z = Rd (far field) */
    box(model, "bot", "comp1", 1, "-1[um]", "Rd*1.01", "-1[um]", "1[um]");
    box(model, "top", "comp1", 1, "-1[um]", "Rd*1.01", "Rd-1[um]", "Rd+1[um]");
    box(model, "out", "comp1", 1, "Rd-1[um]", "Rd+1[um]", "-1[um]", "Rd*1.01");

    model.component("comp1").physics().create("ec", "ConductiveMedia", "geom1");
    model.component("comp1").physics("ec").create("gnd", "Ground", 1);
    model.component("comp1").physics("ec").feature("gnd").selection().named("bot");
    model.component("comp1").physics("ec").create("pot", "ElectricPotential", 1);
    model.component("comp1").physics("ec").feature("pot").selection().named("top");
    model.component("comp1").physics("ec").feature("pot").set("V0", "-E0*Rd");

    model.component("comp1").physics().create("ht", "HeatTransfer", "geom1");
    model.component("comp1").physics("ht").feature("init1").set("Tinit", "T0");
    model.component("comp1").physics("ht").create("tb", "TemperatureBoundary", 1);
    model.component("comp1").physics("ht").feature("tb").selection().named("out");
    model.component("comp1").physics("ht").feature("tb").set("T0", "T0");

    model.component("comp1").multiphysics().create("emh", "ElectromagneticHeating", 2);

    model.component("comp1").mesh().create("mesh1");
    model.component("comp1").mesh("mesh1").create("sz", "Size");
    model.component("comp1").mesh("mesh1").feature("sz").selection().geom("geom1", 2);
    model.component("comp1").mesh("mesh1").feature("sz").selection().named(fib);
    model.component("comp1").mesh("mesh1").feature("sz").set("custom", "on");
    model.component("comp1").mesh("mesh1").feature("sz").set("hmax", "a/2");
    model.component("comp1").mesh("mesh1").feature("sz").set("hmaxactive", true);
    model.component("comp1").mesh("mesh1").create("tri", "FreeTri");

    model.study().create("std1");
    model.study("std1").create("freq", "Frequency");
    model.study("std1").feature("freq").set("plist", "f0");
    model.study("std1").feature("freq").setSolveFor("/physics/ht", false);
    model.study("std1").create("time", "Transient");
    model.study("std1").feature("time").set("tlist", "0 0.1 1 3 10 30 100");
    model.study("std1").feature("time").setSolveFor("/physics/ec", false);
  }

  /* ------------------------------------------------------------ 2. cross-section cell */
  static void crossSection(Model model) {
    model.component().create("comp2", true);
    model.component("comp2").geom().create("geom2", 2);
    GeomSequence g = model.component("comp2").geom("geom2");
    g.lengthUnit("um");
    g.create("sq", "Square");
    g.feature("sq").set("size", "40");
    String[] ids = new String[CENTRES.length];
    for (int i = 0; i < CENTRES.length; i++) {
      ids[i] = "c" + i;
      g.create(ids[i], "Circle");
      g.feature(ids[i]).set("r", "3.5");
      g.feature(ids[i]).set("pos", new double[]{CENTRES[i][0], CENTRES[i][1]});
    }
    g.create("fibres", "Union");
    g.feature("fibres").selection("input").set(ids);
    g.feature("fibres").set("selresult", true);
    g.run();
    String fib = "geom2_fibres_dom";
    materials(model, "comp2", "resin2", "cf2", fib);

    model.component("comp2").physics().create("solid2", "SolidMechanics", "geom2");
    thermalStrain(model, "comp2", "solid2");
  }

  /* ------------------------------------------------------------ 3. fibre end cell */
  static void fibreEnd(Model model) {
    model.component().create("comp3", true);
    model.component("comp3").geom().create("geom3", 2);
    GeomSequence g = model.component("comp3").geom("geom3");
    g.axisymmetric(true);
    g.lengthUnit("um");
    g.create("dom", "Rectangle");
    g.feature("dom").set("size", new String[]{"15", "60"});
    g.create("fib", "Rectangle");
    g.feature("fib").set("size", new String[]{"3.5", "30"});
    g.feature("fib").set("selresult", true);
    g.run();
    materials(model, "comp3", "resin3", "cf3", "geom3_fib_dom");

    model.component("comp3").physics().create("solid3", "SolidMechanics", "geom3");
    thermalStrain(model, "comp3", "solid3");
  }

  /* ------------------------------------------------------------ helpers */
  static void box(Model model, String tag, String comp, int dim, String r0, String r1, String z0, String z1) {
    model.component(comp).selection().create(tag, "Box");
    model.component(comp).selection(tag).set("entitydim", dim);
    model.component(comp).selection(tag).set("xmin", r0);
    model.component(comp).selection(tag).set("xmax", r1);
    model.component(comp).selection(tag).set("ymin", z0);
    model.component(comp).selection(tag).set("ymax", z1);
    model.component(comp).selection(tag).set("condition", "inside");
  }

  /* resin everywhere, then fibre (transversely isotropic) on top */
  static void materials(Model model, String comp, String resin, String cf, String fibreSel) {
    model.component(comp).material().create(resin, "Common");
    Material m = model.component(comp).material(resin);
    m.propertyGroup().create("Enu", "Young's modulus and Poisson's ratio");
    m.propertyGroup("Enu").set("youngsmodulus", "Em");
    m.propertyGroup("Enu").set("poissonsratio", "num");
    m.propertyGroup("def").set("density", "1200[kg/m^3]");
    m.propertyGroup("def").set("thermalexpansioncoefficient", new String[]{"alm"});
    model.component(comp).material().create(cf, "Common");
    Material c = model.component(comp).material(cf);
    c.selection().named(fibreSel);
    c.propertyGroup("def").set("density", "1800[kg/m^3]");
    /* transverse, transverse, axial: the fibre axis is the third material direction in both cells */
    c.propertyGroup("def").set("thermalexpansioncoefficient",
        new String[]{"7e-6[1/K]", "0", "0", "0", "7e-6[1/K]", "0", "0", "0", "-0.4e-6[1/K]"});
  }

  static void thermalStrain(Model model, String comp, String solid) {
    String fib = comp.equals("comp2") ? "geom2_fibres_dom" : "geom3_fib_dom";
    Physics p = model.component(comp).physics(solid);
    p.feature("lemm1").create("te", "ThermalExpansion", 2);
    p.feature("lemm1").feature("te").set("minput_temperature_src", "userdef");
    p.feature("lemm1").feature("te").set("minput_temperature", "Tc");
    p.feature("lemm1").feature("te").set("minput_strainreferencetemperature", "Tsf");

    p.create("lemmf", "LinearElasticModel", 2);
    p.feature("lemmf").selection().named(fib);
    p.feature("lemmf").set("SolidModel", "Orthotropic");
    p.feature("lemmf").set("Evector_mat", "userdef");
    p.feature("lemmf").set("nuvector_mat", "userdef");
    p.feature("lemmf").set("Gvector_mat", "userdef");
    /* material axes follow the geometry: cross-section (x, y, out of plane = fibre axis),
       end cell (r, phi, z = fibre axis). nu13 = nu_at*E_trans/E_axial = nu_ta = 0.02 */
    p.feature("lemmf").set("Evector", new String[]{"15[GPa]", "15[GPa]", "230[GPa]"});
    p.feature("lemmf").set("nuvector", new String[]{"0.3", "0.02", "0.02"});
    p.feature("lemmf").set("Gvector", new String[]{"5.77[GPa]", "27[GPa]", "27[GPa]"});
    p.feature("lemmf").create("te", "ThermalExpansion", 2);
    p.feature("lemmf").feature("te").set("minput_temperature_src", "userdef");
    p.feature("lemmf").feature("te").set("minput_temperature", "Tc");
    p.feature("lemmf").feature("te").set("minput_strainreferencetemperature", "Tsf");
  }

  public static void main(String[] args) {
    run();
  }
}
