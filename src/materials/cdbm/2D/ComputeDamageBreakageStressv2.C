//* This file is part of the MOOSE framework
//* https://www.mooseframework.org
//*
//* All rights reserved, see COPYRIGHT for full restrictions
//* https://github.com/idaholab/moose/blob/master/COPYRIGHT
//*
//* Licensed under LGPL 2.1, please see LICENSE for details
//* https://www.gnu.org/licenses/lgpl-2.1.html

#include "ComputeDamageBreakageStressv2.h"
#include "NestedSolve.h"
#include "FEProblem.h"

/*

v2: Modify the stress computation to include alpha, B computed from subApp

*/

registerMooseObject("farmsApp", ComputeDamageBreakageStressv2);

InputParameters
ComputeDamageBreakageStressv2::validParams()
{ 
  //Note: lambda_o, shear_modulus_o is defined in "ComputeGeneralDamageBreakageStressBase"
  //to initialize _lambda, _shear_modulus material properties
  InputParameters params = ComputeDamageBreakageStressBase::validParams();
  params.addClassDescription("Compute stress using elasticity for small strains");
  
  //constant parameters
  params.addRequiredParam<Real>(            "xi_0", "strain invariants ratio: onset of damage evolution");
  params.addRequiredParam<Real>(            "xi_d", "strain invariants ratio: onset of breakage healing");
  params.addRequiredParam<Real>(            "xi_1", "critical point of three phases");
  params.addRequiredParam<Real>(          "xi_min", "strain invariants ratio: minimum allowable value");
  params.addRequiredParam<Real>(          "xi_max", "strain invariants ratio: maximum allowable value");
  params.addRequiredParam<Real>(              "a0", "parameters in granular states");
  params.addRequiredParam<Real>(              "a1", "parameters in granular states");
  params.addRequiredParam<Real>(              "a2", "parameters in granular states");
  params.addRequiredParam<Real>(              "a3", "parameters in granular states");
  params.addRequiredParam<Real>( "gamma_damaged_r", "coefficient of damage solid modulus");
  params.addRequiredParam<Real>(             "C_g", "material parameter: compliance or fluidity of the fine grain granular material");
  params.addRequiredParam<Real>(              "m1", "coefficient of power law indexes");
  params.addRequiredParam<Real>(              "m2", "coefficient of power law indexes");
  params.addRequiredParam<Real>(               "D", "coefficient of alpha gradient");
  
  //variable parameters
  params.addRequiredCoupledVar("alpha_in", "damage variable computed from subApp");
  params.addRequiredCoupledVar(    "B_in", "breakage variable computed from subApp");
  params.addRequiredCoupledVar("alpha_grad_x", "damage variable gradient component in x computed from subApp");
  params.addRequiredCoupledVar("alpha_grad_y", "damage variable gradient component in y computed from subApp");
  
  //add pore pressure
  params.addParam<Real>("effec_sts_coeff", 0.0, "effective stress coefficient (along with pore pressure)");
  params.addCoupledVar("pressure", "pore pressure");

  //add option
  params.addRequiredParam<int>("option","specify the option using this stress material object");

  return params;
}

ComputeDamageBreakageStressv2::ComputeDamageBreakageStressv2(const InputParameters & parameters)
  : ComputeDamageBreakageStressBase(parameters),
    _static_initial_stress_tensor(getMaterialPropertyByName<RankTwoTensor>("static_initial_stress_tensor")),
    _xi_0(getParam<Real>("xi_0")),
    _xi_d(getParam<Real>("xi_d")),
    _xi_1(getParam<Real>("xi_1")),
    _xi_min(getParam<Real>("xi_min")),
    _xi_max(getParam<Real>("xi_max")),
    _a0(getParam<Real>("a0")),
    _a1(getParam<Real>("a1")),
    _a2(getParam<Real>("a2")),
    _a3(getParam<Real>("a3")),
    _gamma_damaged_r(getParam<Real>("gamma_damaged_r")),
    _C_g(getParam<Real>("C_g")),
    _m1(getParam<Real>("m1")),
    _m2(getParam<Real>("m2")),
    _principal_strain(declareProperty<Real>("principal_strain")),
    _eqv_plastic_strain(declareProperty<Real>("eqv_plastic_strain")),
    _plastic_work(declareProperty<Real>("plastic_work")),
    _plastic_work_rate(declareProperty<Real>("plastic_work_rate")),
    _resolved_sigma_11(declareProperty<Real>("resolved_sigma_11")),
    _resolved_sigma_12(declareProperty<Real>("resolved_sigma_12")),
    _resolved_sigma_22(declareProperty<Real>("resolved_sigma_22")),
    _resolved_sigma_33(declareProperty<Real>("resolved_sigma_33")),
    _resolved_epsp_rate_11(declareProperty<Real>("resolved_epsp_rate_11")),
    _resolved_epsp_rate_12(declareProperty<Real>("resolved_epsp_rate_12")),
    _resolved_epsp_rate_22(declareProperty<Real>("resolved_epsp_rate_22")),
    _resolved_epsp_rate_33(declareProperty<Real>("resolved_epsp_rate_33")),
    _alpha_damagedvar_old(getMaterialPropertyOldByName<Real>("alpha_damagedvar")),
    _B_old(getMaterialPropertyOldByName<Real>("B")),
    _xi_old(getMaterialPropertyOldByName<Real>("xi")),
    _I1_old(getMaterialPropertyOldByName<Real>("I1")),
    _I2_old(getMaterialPropertyOldByName<Real>("I2")),
    _lambda_old(getMaterialPropertyOldByName<Real>("lambda")),
    _shear_modulus_old(getMaterialPropertyOldByName<Real>("shear_modulus")),
    _gamma_damaged_old(getMaterialPropertyOldByName<Real>("gamma_damaged")),
    _eps_total_old(getMaterialPropertyOldByName<RankTwoTensor>("eps_total")),
    _mechanical_strain_old(getMaterialPropertyOldByName<RankTwoTensor>("mechanical_strain")),
    _eps_p_old(getMaterialPropertyOldByName<RankTwoTensor>("eps_p")),
    _eps_e_old(getMaterialPropertyOldByName<RankTwoTensor>("eps_e")),
    _eqv_plastic_strain_old(getMaterialPropertyOldByName<Real>("eqv_plastic_strain")),
    _alpha_in(coupledValue("alpha_in")),
    _B_in(coupledValue("B_in")),
    _alpha_grad_x(coupledValue("alpha_grad_x")),
    _alpha_grad_y(coupledValue("alpha_grad_y")),
    _effec_sts_coeff(isParamValid("effec_sts_coeff") ? getParam<Real>("effec_sts_coeff") : 0.0),
    _is_pressure_coupled(isCoupled("pressure")),
    _pressure(_is_pressure_coupled ? &coupledValue("pressure") : nullptr),
    _option(getParam<int>("option")),
    _density(getMaterialPropertyByName<Real>("density")),
    _D(getParam<Real>("D"))
{
}

void
ComputeDamageBreakageStressv2::initialSetup()
{
  // _base_name + "unstabilized_deformation_gradient" is only declared if we're
  // using the Lagrangian kernels.  It's okay to invoke this small strain
  // material if you are using that kernel system and the
  // ComputeLagrangianWrappedStress wrapper
  if (hasBlockMaterialProperty<RankTwoTensor>(_base_name + "strain_increment") &&
      !hasBlockMaterialProperty<RankTwoTensor>(_base_name + "unstabilized_deformation_gradient"))
    mooseError("This linear elastic stress calculation only works for small strains; use "
               "ComputeFiniteStrainElasticStress for simulations using incremental and finite "
               "strains.");

  //check option 2 
  if (_effec_sts_coeff == 0.0 && _option == 2)
  {mooseError("Nonzero effective stress coefficient is needed for option 2 !");}
               
}

void
ComputeDamageBreakageStressv2::computeQpStress()
{ 

  if (_t == 0.0)
  {
    setupInitial(); 
    //initialize lambda, shear_modulus, gamma_damaged
    //alpha_damagedvar, B, eps_p, eps_e, eps_total, sts_total, I1, I2, xi,
    //shear_wave_speed, pressure_wave_speed
  }
  else{

    //execute before system solve
    if (_fe_problem.getCurrentExecuteOnFlag()=="LINEAR"){
      
      /* 
      compute alpha and B parameters
      */

      //alpha, B are updated
      Real alpha_out = _alpha_in[_qp];
      Real B_out = _B_in[_qp];

      //grad_alpha
      Real alpha_grad_x = _alpha_grad_x[_qp];
      Real alpha_grad_y = _alpha_grad_y[_qp];
      Real D = _D;

      //save alpha and B
      _alpha_damagedvar[_qp] = alpha_out;
      _B[_qp] = B_out;

      /*
        update modulus
      */

      //lambda, shear_modulus, gamma_damaged are updated
      Real lambda_out = _lambda_o;
      Real shear_modulus_out = _shear_modulus_o + alpha_out * _xi_0 * _gamma_damaged_r;
      Real gamma_damaged_out = alpha_out * _gamma_damaged_r;

      //save
      _lambda[_qp] = lambda_out;
      _shear_modulus[_qp] = shear_modulus_out;
      _gamma_damaged[_qp] = gamma_damaged_out;

      /*
        update shear/pressure wave speed
      */

      Real density = _density[_qp];

      _shear_wave_speed[_qp] = std::sqrt( ( shear_modulus_out ) / ( density ) );
      _pressure_wave_speed[_qp] = std::sqrt( ( lambda_out + 2 * shear_modulus_out ) / ( density ) );

      /*
        compute strain
      */

      //eps_p, eps_e, eps_total are updated
      //Retrieve parameter values
      //strain: total, viscoelastic
      RankTwoTensor eps_total_change = _mechanical_strain[_qp];
      RankTwoTensor eps_total_change_old = _mechanical_strain_old[_qp];
      RankTwoTensor eps_total_change_inc = eps_total_change - eps_total_change_old;

      //get total strain (add increment)
      RankTwoTensor eps_total = _eps_total_old[_qp] + eps_total_change_inc;

      //take the viscoelastic strain from the previous time step
      RankTwoTensor eps_viscoelastic = _eps_p_old[_qp];
        
      //take updated parameters
      Real lambda = lambda_out;
      Real shear_modulus = shear_modulus_out;
      Real gamma_damaged = gamma_damaged_out;
      Real B = B_out;

      //Define components
      Real eps11p_pre = eps_viscoelastic(0,0);
      Real eps22p_pre = eps_viscoelastic(1,1);
      Real eps12p_pre = eps_viscoelastic(0,1);
      Real eps33p_pre = eps_viscoelastic(2,2);
      Real eps11t = eps_total(0,0);
      Real eps22t = eps_total(1,1);
      Real eps12t = eps_total(0,1);
      Real eps33t = 0.0; //assume plane strain condition

      auto compute = [&](const NestedSolve::Value<> & guess,
                          NestedSolve::Value<> & residual,
                          NestedSolve::Jacobian<> & jacobian)
      {
          //current viscoelastic strain (with increment unknown)
          //Note: 
          //guess(0) = eps11p_inc
          //guess(1) = eps22p_inc
          //guess(2) = eps12p_inc
          //guess(3) = eps33p_inc

          Real eps11p = eps11p_pre + guess(0);
          Real eps22p = eps22p_pre + guess(1);
          Real eps12p = eps12p_pre + guess(2);
          Real eps33p = eps33p_pre + guess(3);

          //compute elastic strain
          Real eps11e = eps11t - eps11p;
          Real eps22e = eps22t - eps22p;
          Real eps12e = eps12t - eps12p;
          Real eps33e = eps33t - eps33p;

          //represent I1 I2 xi using elastic strain
          Real I1 = eps11e + eps22e + eps33e;
          Real I2 = eps11e * eps11e + eps22e * eps22e + 2 * eps12e * eps12e + eps33e * eps33e;
          Real xi = I1 / sqrt(I2);

          //Represent sigma (solid(s) + granular(b))
          Real sigma11_s = ( lambda - gamma_damaged / xi ) * I1 + ( 2 * shear_modulus - gamma_damaged * xi ) * eps11e;
          Real sigma11_b = ( 2 * _a2 + _a1 / xi + 3 * _a3 * xi ) * I1 + ( 2 * _a0 + _a1 * xi - _a3 * pow(xi,3) ) * eps11e;
          Real sigma22_s = ( lambda - gamma_damaged / xi ) * I1 + ( 2 * shear_modulus - gamma_damaged * xi ) * eps22e;
          Real sigma22_b = ( 2 * _a2 + _a1 / xi + 3 * _a3 * xi ) * I1 + ( 2 * _a0 + _a1 * xi - _a3 * pow(xi,3) ) * eps22e;
          Real sigma12_s = ( 2 * shear_modulus - gamma_damaged * xi ) * eps12e;
          Real sigma12_b = ( 2 * _a0 + _a1 * xi - _a3 * pow(xi,3) ) * eps12e;

          //nullptr will cause segfault 11 if you try to access it!
          if ( _is_pressure_coupled ){
              sigma11_s = sigma11_s - _effec_sts_coeff * (*_pressure)[_qp];
              sigma22_s = sigma22_s - _effec_sts_coeff * (*_pressure)[_qp];
          }

          //Represent total stress
          Real sigma11_t = (1 - B) * sigma11_s + B * sigma11_b;
          Real sigma22_t = (1 - B) * sigma22_s + B * sigma22_b;
          Real sigma12_t = (1 - B) * sigma12_s + B * sigma12_b;
          
          //Compute sigma33_t
          //nu can still be evaluted using current lambda and shear_modulus
          Real nu = lambda / ( 2 * ( lambda + shear_modulus ));
          Real sigma33_t = nu * ( sigma11_t + sigma22_t );

          //Represent deviatoric stress
          Real sigma_d11 = sigma11_t - 1.0/3.0 * (sigma11_t + sigma22_t + sigma33_t);
          Real sigma_d22 = sigma22_t - 1.0/3.0 * (sigma11_t + sigma22_t + sigma33_t);
          Real sigma_d33 = sigma33_t - 1.0/3.0 * (sigma11_t + sigma22_t + sigma33_t);
          Real sigma_d12 = sigma12_t;

          //Setup equations
          ///residual
          residual(0) = guess(0) - _dt * _C_g * pow(B,_m1) * pow(sigma_d11,_m2);
          residual(1) = guess(1) - _dt * _C_g * pow(B,_m1) * pow(sigma_d22,_m2);
          residual(2) = guess(2) - _dt * _C_g * pow(B,_m1) * pow(sigma_d12,_m2);
          residual(3) = guess(3) - _dt * _C_g * pow(B,_m1) * pow(sigma_d33,_m2);

          ///jacobian //too long ...
          ///Define parameters
          Real minus_eps11e = guess(0) - eps11t + eps11p_pre;
          Real minus_eps22e = guess(1) - eps22t + eps22p_pre;
          Real minus_eps12e = guess(2) - eps12t + eps12p_pre;
          Real minus_eps33e = guess(3) - eps33t + eps33p_pre;
          Real minus_eps_tr = minus_eps11e + minus_eps22e + minus_eps33e;
          Real minus_epse_I2 = pow(minus_eps11e,2) + 2*pow(minus_eps12e,2) + pow(minus_eps22e,2) + pow(minus_eps33e,2);
          jacobian(0,0) = pow(B,_m1)*_C_g*_dt*_m2*pow((B*((2*_a0 - (_a1*(minus_eps_tr))/pow(minus_epse_I2,0.5) + (_a3*pow(minus_eps_tr,3.0))/pow(minus_epse_I2,1.5))*(minus_eps22e) - ((3*_a3*(minus_eps_tr))/pow(minus_epse_I2,0.5) - 2*_a2 + (_a1*pow(minus_epse_I2,0.5))/(minus_eps_tr))*(minus_eps_tr)))/3 - (2*B*((2*_a0 - (_a1*(minus_eps_tr))/pow(minus_epse_I2,0.5) + (_a3*pow(minus_eps_tr,3.0))/pow(minus_epse_I2,1.5))*(minus_eps11e) - ((3*_a3*(minus_eps_tr))/pow(minus_epse_I2,0.5) - 2*_a2 + (_a1*pow(minus_epse_I2,0.5))/(minus_eps_tr))*(minus_eps_tr)))/3 + (nu*(B*((2*_a0 - (_a1*(minus_eps_tr))/pow(minus_epse_I2,0.5) + (_a3*pow(minus_eps_tr,3.0))/pow(minus_epse_I2,1.5))*(minus_eps11e) - ((3*_a3*(minus_eps_tr))/pow(minus_epse_I2,0.5) - 2*_a2 + (_a1*pow(minus_epse_I2,0.5))/(minus_eps_tr))*(minus_eps_tr)) + B*((2*_a0 - (_a1*(minus_eps_tr))/pow(minus_epse_I2,0.5) + (_a3*pow(minus_eps_tr,3.0))/pow(minus_epse_I2,1.5))*(minus_eps22e) - ((3*_a3*(minus_eps_tr))/pow(minus_epse_I2,0.5) - 2*_a2 + (_a1*pow(minus_epse_I2,0.5))/(minus_eps_tr))*(minus_eps_tr)) - (B - 1)*((2*shear_modulus + (gamma_damaged*(minus_eps_tr))/pow(minus_epse_I2,0.5))*(minus_eps11e) + (lambda + (gamma_damaged*pow(minus_epse_I2,0.5))/(minus_eps_tr))*(minus_eps_tr)) - (B - 1)*((2*shear_modulus + (gamma_damaged*(minus_eps_tr))/pow(minus_epse_I2,0.5))*(minus_eps22e) + (lambda + (gamma_damaged*pow(minus_epse_I2,0.5))/(minus_eps_tr))*(minus_eps_tr))))/3 + (2*(B - 1)*((2*shear_modulus + (gamma_damaged*(minus_eps_tr))/pow(minus_epse_I2,0.5))*(minus_eps11e) + (lambda + (gamma_damaged*pow(minus_epse_I2,0.5))/(minus_eps_tr))*(minus_eps_tr)))/3 - ((B - 1)*((2*shear_modulus + (gamma_damaged*(minus_eps_tr))/pow(minus_epse_I2,0.5))*(minus_eps22e) + (lambda + (gamma_damaged*pow(minus_epse_I2,0.5))/(minus_eps_tr))*(minus_eps_tr)))/3,_m2 - 1)*((B*((minus_eps22e)*(_a1/pow(minus_epse_I2,0.5) - (3*_a3*pow(minus_eps_tr,2.0))/pow(minus_epse_I2,1.5) + (3*_a3*(2*minus_eps11e)*pow(minus_eps_tr,3.0))/(2*pow(minus_epse_I2,2.5)) - (_a1*(2*minus_eps11e)*(minus_eps_tr))/(2*pow(minus_epse_I2,1.5))) - 2*_a2 + ((3*_a3)/pow(minus_epse_I2,0.5) - (_a1*pow(minus_epse_I2,0.5))/pow(minus_eps_tr,2.0) + (_a1*(2*minus_eps11e))/(2*pow(minus_epse_I2,0.5)*(minus_eps_tr)) - (3*_a3*(2*minus_eps11e)*(minus_eps_tr))/(2*pow(minus_epse_I2,1.5)))*(minus_eps_tr) + (3*_a3*(minus_eps_tr))/pow(minus_epse_I2,0.5) + (_a1*pow(minus_epse_I2,0.5))/(minus_eps_tr)))/3 + (nu*(B*((minus_eps22e)*(_a1/pow(minus_epse_I2,0.5) - (3*_a3*pow(minus_eps_tr,2.0))/pow(minus_epse_I2,1.5) + (3*_a3*(2*minus_eps11e)*pow(minus_eps_tr,3.0))/(2*pow(minus_epse_I2,2.5)) - (_a1*(2*minus_eps11e)*(minus_eps_tr))/(2*pow(minus_epse_I2,1.5))) - 2*_a2 + ((3*_a3)/pow(minus_epse_I2,0.5) - (_a1*pow(minus_epse_I2,0.5))/pow(minus_eps_tr,2.0) + (_a1*(2*minus_eps11e))/(2*pow(minus_epse_I2,0.5)*(minus_eps_tr)) - (3*_a3*(2*minus_eps11e)*(minus_eps_tr))/(2*pow(minus_epse_I2,1.5)))*(minus_eps_tr) + (3*_a3*(minus_eps_tr))/pow(minus_epse_I2,0.5) + (_a1*pow(minus_epse_I2,0.5))/(minus_eps_tr)) + (B - 1)*(lambda - ((gamma_damaged*pow(minus_epse_I2,0.5))/pow(minus_eps_tr,2.0) - (gamma_damaged*(2*minus_eps11e))/(2*pow(minus_epse_I2,0.5)*(minus_eps_tr)))*(minus_eps_tr) + (gamma_damaged/pow(minus_epse_I2,0.5) - (gamma_damaged*(2*minus_eps11e)*(minus_eps_tr))/(2*pow(minus_epse_I2,1.5)))*(minus_eps22e) + (gamma_damaged*pow(minus_epse_I2,0.5))/(minus_eps_tr)) + (B - 1)*(lambda + 2*shear_modulus - ((gamma_damaged*pow(minus_epse_I2,0.5))/pow(minus_eps_tr,2.0) - (gamma_damaged*(2*minus_eps11e))/(2*pow(minus_epse_I2,0.5)*(minus_eps_tr)))*(minus_eps_tr) + (gamma_damaged/pow(minus_epse_I2,0.5) - (gamma_damaged*(2*minus_eps11e)*(minus_eps_tr))/(2*pow(minus_epse_I2,1.5)))*(minus_eps11e) + (gamma_damaged*(minus_eps_tr))/pow(minus_epse_I2,0.5) + (gamma_damaged*pow(minus_epse_I2,0.5))/(minus_eps_tr)) + B*((minus_eps11e)*(_a1/pow(minus_epse_I2,0.5) - (3*_a3*pow(minus_eps_tr,2.0))/pow(minus_epse_I2,1.5) + (3*_a3*(2*minus_eps11e)*pow(minus_eps_tr,3.0))/(2*pow(minus_epse_I2,2.5)) - (_a1*(2*minus_eps11e)*(minus_eps_tr))/(2*pow(minus_epse_I2,1.5))) - 2*_a2 - 2*_a0 + ((3*_a3)/pow(minus_epse_I2,0.5) - (_a1*pow(minus_epse_I2,0.5))/pow(minus_eps_tr,2.0) + (_a1*(2*minus_eps11e))/(2*pow(minus_epse_I2,0.5)*(minus_eps_tr)) - (3*_a3*(2*minus_eps11e)*(minus_eps_tr))/(2*pow(minus_epse_I2,1.5)))*(minus_eps_tr) + (_a1*(minus_eps_tr))/pow(minus_epse_I2,0.5) + (3*_a3*(minus_eps_tr))/pow(minus_epse_I2,0.5) + (_a1*pow(minus_epse_I2,0.5))/(minus_eps_tr) - (_a3*pow(minus_eps_tr,3.0))/pow(minus_epse_I2,1.5))))/3 + ((B - 1)*(lambda - ((gamma_damaged*pow(minus_epse_I2,0.5))/pow(minus_eps_tr,2.0) - (gamma_damaged*(2*minus_eps11e))/(2*pow(minus_epse_I2,0.5)*(minus_eps_tr)))*(minus_eps_tr) + (gamma_damaged/pow(minus_epse_I2,0.5) - (gamma_damaged*(2*minus_eps11e)*(minus_eps_tr))/(2*pow(minus_epse_I2,1.5)))*(minus_eps22e) + (gamma_damaged*pow(minus_epse_I2,0.5))/(minus_eps_tr)))/3 - (2*(B - 1)*(lambda + 2*shear_modulus - ((gamma_damaged*pow(minus_epse_I2,0.5))/pow(minus_eps_tr,2.0) - (gamma_damaged*(2*minus_eps11e))/(2*pow(minus_epse_I2,0.5)*(minus_eps_tr)))*(minus_eps_tr) + (gamma_damaged/pow(minus_epse_I2,0.5) - (gamma_damaged*(2*minus_eps11e)*(minus_eps_tr))/(2*pow(minus_epse_I2,1.5)))*(minus_eps11e) + (gamma_damaged*(minus_eps_tr))/pow(minus_epse_I2,0.5) + (gamma_damaged*pow(minus_epse_I2,0.5))/(minus_eps_tr)))/3 - (2*B*((minus_eps11e)*(_a1/pow(minus_epse_I2,0.5) - (3*_a3*pow(minus_eps_tr,2.0))/pow(minus_epse_I2,1.5) + (3*_a3*(2*minus_eps11e)*pow(minus_eps_tr,3.0))/(2*pow(minus_epse_I2,2.5)) - (_a1*(2*minus_eps11e)*(minus_eps_tr))/(2*pow(minus_epse_I2,1.5))) - 2*_a2 - 2*_a0 + ((3*_a3)/pow(minus_epse_I2,0.5) - (_a1*pow(minus_epse_I2,0.5))/pow(minus_eps_tr,2.0) + (_a1*(2*minus_eps11e))/(2*pow(minus_epse_I2,0.5)*(minus_eps_tr)) - (3*_a3*(2*minus_eps11e)*(minus_eps_tr))/(2*pow(minus_epse_I2,1.5)))*(minus_eps_tr) + (_a1*(minus_eps_tr))/pow(minus_epse_I2,0.5) + (3*_a3*(minus_eps_tr))/pow(minus_epse_I2,0.5) + (_a1*pow(minus_epse_I2,0.5))/(minus_eps_tr) - (_a3*pow(minus_eps_tr,3.0))/pow(minus_epse_I2,1.5)))/3) + 1;
          jacobian(0,1) = pow(B,_m1)*_C_g*_dt*_m2*pow((B*((2*_a0 - (_a1*(minus_eps_tr))/pow(minus_epse_I2,0.5) + (_a3*pow(minus_eps_tr,3.0))/pow(minus_epse_I2,1.5))*(minus_eps22e) - ((3*_a3*(minus_eps_tr))/pow(minus_epse_I2,0.5) - 2*_a2 + (_a1*pow(minus_epse_I2,0.5))/(minus_eps_tr))*(minus_eps_tr)))/3 - (2*B*((2*_a0 - (_a1*(minus_eps_tr))/pow(minus_epse_I2,0.5) + (_a3*pow(minus_eps_tr,3.0))/pow(minus_epse_I2,1.5))*(minus_eps11e) - ((3*_a3*(minus_eps_tr))/pow(minus_epse_I2,0.5) - 2*_a2 + (_a1*pow(minus_epse_I2,0.5))/(minus_eps_tr))*(minus_eps_tr)))/3 + (nu*(B*((2*_a0 - (_a1*(minus_eps_tr))/pow(minus_epse_I2,0.5) + (_a3*pow(minus_eps_tr,3.0))/pow(minus_epse_I2,1.5))*(minus_eps11e) - ((3*_a3*(minus_eps_tr))/pow(minus_epse_I2,0.5) - 2*_a2 + (_a1*pow(minus_epse_I2,0.5))/(minus_eps_tr))*(minus_eps_tr)) + B*((2*_a0 - (_a1*(minus_eps_tr))/pow(minus_epse_I2,0.5) + (_a3*pow(minus_eps_tr,3.0))/pow(minus_epse_I2,1.5))*(minus_eps22e) - ((3*_a3*(minus_eps_tr))/pow(minus_epse_I2,0.5) - 2*_a2 + (_a1*pow(minus_epse_I2,0.5))/(minus_eps_tr))*(minus_eps_tr)) - (B - 1)*((2*shear_modulus + (gamma_damaged*(minus_eps_tr))/pow(minus_epse_I2,0.5))*(minus_eps11e) + (lambda + (gamma_damaged*pow(minus_epse_I2,0.5))/(minus_eps_tr))*(minus_eps_tr)) - (B - 1)*((2*shear_modulus + (gamma_damaged*(minus_eps_tr))/pow(minus_epse_I2,0.5))*(minus_eps22e) + (lambda + (gamma_damaged*pow(minus_epse_I2,0.5))/(minus_eps_tr))*(minus_eps_tr))))/3 + (2*(B - 1)*((2*shear_modulus + (gamma_damaged*(minus_eps_tr))/pow(minus_epse_I2,0.5))*(minus_eps11e) + (lambda + (gamma_damaged*pow(minus_epse_I2,0.5))/(minus_eps_tr))*(minus_eps_tr)))/3 - ((B - 1)*((2*shear_modulus + (gamma_damaged*(minus_eps_tr))/pow(minus_epse_I2,0.5))*(minus_eps22e) + (lambda + (gamma_damaged*pow(minus_epse_I2,0.5))/(minus_eps_tr))*(minus_eps_tr)))/3,_m2 - 1)*((nu*(B*((minus_eps11e)*(_a1/pow(minus_epse_I2,0.5) - (3*_a3*pow(minus_eps_tr,2.0))/pow(minus_epse_I2,1.5) + (3*_a3*(2*minus_eps22e)*pow(minus_eps_tr,3.0))/(2*pow(minus_epse_I2,2.5)) - (_a1*(2*minus_eps22e)*(minus_eps_tr))/(2*pow(minus_epse_I2,1.5))) - 2*_a2 + ((3*_a3)/pow(minus_epse_I2,0.5) - (_a1*pow(minus_epse_I2,0.5))/pow(minus_eps_tr,2.0) + (_a1*(2*minus_eps22e))/(2*pow(minus_epse_I2,0.5)*(minus_eps_tr)) - (3*_a3*(2*minus_eps22e)*(minus_eps_tr))/(2*pow(minus_epse_I2,1.5)))*(minus_eps_tr) + (3*_a3*(minus_eps_tr))/pow(minus_epse_I2,0.5) + (_a1*pow(minus_epse_I2,0.5))/(minus_eps_tr)) + (B - 1)*(lambda - ((gamma_damaged*pow(minus_epse_I2,0.5))/pow(minus_eps_tr,2.0) - (gamma_damaged*(2*minus_eps22e))/(2*pow(minus_epse_I2,0.5)*(minus_eps_tr)))*(minus_eps_tr) + (gamma_damaged/pow(minus_epse_I2,0.5) - (gamma_damaged*(2*minus_eps22e)*(minus_eps_tr))/(2*pow(minus_epse_I2,1.5)))*(minus_eps11e) + (gamma_damaged*pow(minus_epse_I2,0.5))/(minus_eps_tr)) + (B - 1)*(lambda + 2*shear_modulus - ((gamma_damaged*pow(minus_epse_I2,0.5))/pow(minus_eps_tr,2.0) - (gamma_damaged*(2*minus_eps22e))/(2*pow(minus_epse_I2,0.5)*(minus_eps_tr)))*(minus_eps_tr) + (gamma_damaged/pow(minus_epse_I2,0.5) - (gamma_damaged*(2*minus_eps22e)*(minus_eps_tr))/(2*pow(minus_epse_I2,1.5)))*(minus_eps22e) + (gamma_damaged*(minus_eps_tr))/pow(minus_epse_I2,0.5) + (gamma_damaged*pow(minus_epse_I2,0.5))/(minus_eps_tr)) + B*((minus_eps22e)*(_a1/pow(minus_epse_I2,0.5) - (3*_a3*pow(minus_eps_tr,2.0))/pow(minus_epse_I2,1.5) + (3*_a3*(2*minus_eps22e)*pow(minus_eps_tr,3.0))/(2*pow(minus_epse_I2,2.5)) - (_a1*(2*minus_eps22e)*(minus_eps_tr))/(2*pow(minus_epse_I2,1.5))) - 2*_a2 - 2*_a0 + ((3*_a3)/pow(minus_epse_I2,0.5) - (_a1*pow(minus_epse_I2,0.5))/pow(minus_eps_tr,2.0) + (_a1*(2*minus_eps22e))/(2*pow(minus_epse_I2,0.5)*(minus_eps_tr)) - (3*_a3*(2*minus_eps22e)*(minus_eps_tr))/(2*pow(minus_epse_I2,1.5)))*(minus_eps_tr) + (_a1*(minus_eps_tr))/pow(minus_epse_I2,0.5) + (3*_a3*(minus_eps_tr))/pow(minus_epse_I2,0.5) + (_a1*pow(minus_epse_I2,0.5))/(minus_eps_tr) - (_a3*pow(minus_eps_tr,3.0))/pow(minus_epse_I2,1.5))))/3 - (2*B*((minus_eps11e)*(_a1/pow(minus_epse_I2,0.5) - (3*_a3*pow(minus_eps_tr,2.0))/pow(minus_epse_I2,1.5) + (3*_a3*(2*minus_eps22e)*pow(minus_eps_tr,3.0))/(2*pow(minus_epse_I2,2.5)) - (_a1*(2*minus_eps22e)*(minus_eps_tr))/(2*pow(minus_epse_I2,1.5))) - 2*_a2 + ((3*_a3)/pow(minus_epse_I2,0.5) - (_a1*pow(minus_epse_I2,0.5))/pow(minus_eps_tr,2.0) + (_a1*(2*minus_eps22e))/(2*pow(minus_epse_I2,0.5)*(minus_eps_tr)) - (3*_a3*(2*minus_eps22e)*(minus_eps_tr))/(2*pow(minus_epse_I2,1.5)))*(minus_eps_tr) + (3*_a3*(minus_eps_tr))/pow(minus_epse_I2,0.5) + (_a1*pow(minus_epse_I2,0.5))/(minus_eps_tr)))/3 - (2*(B - 1)*(lambda - ((gamma_damaged*pow(minus_epse_I2,0.5))/pow(minus_eps_tr,2.0) - (gamma_damaged*(2*minus_eps22e))/(2*pow(minus_epse_I2,0.5)*(minus_eps_tr)))*(minus_eps_tr) + (gamma_damaged/pow(minus_epse_I2,0.5) - (gamma_damaged*(2*minus_eps22e)*(minus_eps_tr))/(2*pow(minus_epse_I2,1.5)))*(minus_eps11e) + (gamma_damaged*pow(minus_epse_I2,0.5))/(minus_eps_tr)))/3 + ((B - 1)*(lambda + 2*shear_modulus - ((gamma_damaged*pow(minus_epse_I2,0.5))/pow(minus_eps_tr,2.0) - (gamma_damaged*(2*minus_eps22e))/(2*pow(minus_epse_I2,0.5)*(minus_eps_tr)))*(minus_eps_tr) + (gamma_damaged/pow(minus_epse_I2,0.5) - (gamma_damaged*(2*minus_eps22e)*(minus_eps_tr))/(2*pow(minus_epse_I2,1.5)))*(minus_eps22e) + (gamma_damaged*(minus_eps_tr))/pow(minus_epse_I2,0.5) + (gamma_damaged*pow(minus_epse_I2,0.5))/(minus_eps_tr)))/3 + (B*((minus_eps22e)*(_a1/pow(minus_epse_I2,0.5) - (3*_a3*pow(minus_eps_tr,2.0))/pow(minus_epse_I2,1.5) + (3*_a3*(2*minus_eps22e)*pow(minus_eps_tr,3.0))/(2*pow(minus_epse_I2,2.5)) - (_a1*(2*minus_eps22e)*(minus_eps_tr))/(2*pow(minus_epse_I2,1.5))) - 2*_a2 - 2*_a0 + ((3*_a3)/pow(minus_epse_I2,0.5) - (_a1*pow(minus_epse_I2,0.5))/pow(minus_eps_tr,2.0) + (_a1*(2*minus_eps22e))/(2*pow(minus_epse_I2,0.5)*(minus_eps_tr)) - (3*_a3*(2*minus_eps22e)*(minus_eps_tr))/(2*pow(minus_epse_I2,1.5)))*(minus_eps_tr) + (_a1*(minus_eps_tr))/pow(minus_epse_I2,0.5) + (3*_a3*(minus_eps_tr))/pow(minus_epse_I2,0.5) + (_a1*pow(minus_epse_I2,0.5))/(minus_eps_tr) - (_a3*pow(minus_eps_tr,3.0))/pow(minus_epse_I2,1.5)))/3);
          jacobian(0,2) = pow(B,_m1)*_C_g*_dt*_m2*pow((B*((2*_a0 - (_a1*(minus_eps_tr))/pow(minus_epse_I2,0.5) + (_a3*pow(minus_eps_tr,3.0))/pow(minus_epse_I2,1.5))*(minus_eps22e) - ((3*_a3*(minus_eps_tr))/pow(minus_epse_I2,0.5) - 2*_a2 + (_a1*pow(minus_epse_I2,0.5))/(minus_eps_tr))*(minus_eps_tr)))/3 - (2*B*((2*_a0 - (_a1*(minus_eps_tr))/pow(minus_epse_I2,0.5) + (_a3*pow(minus_eps_tr,3.0))/pow(minus_epse_I2,1.5))*(minus_eps11e) - ((3*_a3*(minus_eps_tr))/pow(minus_epse_I2,0.5) - 2*_a2 + (_a1*pow(minus_epse_I2,0.5))/(minus_eps_tr))*(minus_eps_tr)))/3 + (nu*(B*((2*_a0 - (_a1*(minus_eps_tr))/pow(minus_epse_I2,0.5) + (_a3*pow(minus_eps_tr,3.0))/pow(minus_epse_I2,1.5))*(minus_eps11e) - ((3*_a3*(minus_eps_tr))/pow(minus_epse_I2,0.5) - 2*_a2 + (_a1*pow(minus_epse_I2,0.5))/(minus_eps_tr))*(minus_eps_tr)) + B*((2*_a0 - (_a1*(minus_eps_tr))/pow(minus_epse_I2,0.5) + (_a3*pow(minus_eps_tr,3.0))/pow(minus_epse_I2,1.5))*(minus_eps22e) - ((3*_a3*(minus_eps_tr))/pow(minus_epse_I2,0.5) - 2*_a2 + (_a1*pow(minus_epse_I2,0.5))/(minus_eps_tr))*(minus_eps_tr)) - (B - 1)*((2*shear_modulus + (gamma_damaged*(minus_eps_tr))/pow(minus_epse_I2,0.5))*(minus_eps11e) + (lambda + (gamma_damaged*pow(minus_epse_I2,0.5))/(minus_eps_tr))*(minus_eps_tr)) - (B - 1)*((2*shear_modulus + (gamma_damaged*(minus_eps_tr))/pow(minus_epse_I2,0.5))*(minus_eps22e) + (lambda + (gamma_damaged*pow(minus_epse_I2,0.5))/(minus_eps_tr))*(minus_eps_tr))))/3 + (2*(B - 1)*((2*shear_modulus + (gamma_damaged*(minus_eps_tr))/pow(minus_epse_I2,0.5))*(minus_eps11e) + (lambda + (gamma_damaged*pow(minus_epse_I2,0.5))/(minus_eps_tr))*(minus_eps_tr)))/3 - ((B - 1)*((2*shear_modulus + (gamma_damaged*(minus_eps_tr))/pow(minus_epse_I2,0.5))*(minus_eps22e) + (lambda + (gamma_damaged*pow(minus_epse_I2,0.5))/(minus_eps_tr))*(minus_eps_tr)))/3,_m2 - 1)*((nu*(B*(((3*_a3*(4*minus_eps12e)*pow(minus_eps_tr,3.0))/(2*pow(minus_epse_I2,2.5)) - (_a1*(4*minus_eps12e)*(minus_eps_tr))/(2*pow(minus_epse_I2,1.5)))*(minus_eps11e) + ((_a1*(4*minus_eps12e))/(2*pow(minus_epse_I2,0.5)*(minus_eps_tr)) - (3*_a3*(4*minus_eps12e)*(minus_eps_tr))/(2*pow(minus_epse_I2,1.5)))*(minus_eps_tr)) + B*(((3*_a3*(4*minus_eps12e)*pow(minus_eps_tr,3.0))/(2*pow(minus_epse_I2,2.5)) - (_a1*(4*minus_eps12e)*(minus_eps_tr))/(2*pow(minus_epse_I2,1.5)))*(minus_eps22e) + ((_a1*(4*minus_eps12e))/(2*pow(minus_epse_I2,0.5)*(minus_eps_tr)) - (3*_a3*(4*minus_eps12e)*(minus_eps_tr))/(2*pow(minus_epse_I2,1.5)))*(minus_eps_tr)) + (B - 1)*((gamma_damaged*(4*minus_eps12e))/(2*pow(minus_epse_I2,0.5)) - (gamma_damaged*(4*minus_eps12e)*(minus_eps11e)*(minus_eps_tr))/(2*pow(minus_epse_I2,1.5))) + (B - 1)*((gamma_damaged*(4*minus_eps12e))/(2*pow(minus_epse_I2,0.5)) - (gamma_damaged*(4*minus_eps12e)*(minus_eps22e)*(minus_eps_tr))/(2*pow(minus_epse_I2,1.5)))))/3 - (2*B*(((3*_a3*(4*minus_eps12e)*pow(minus_eps_tr,3.0))/(2*pow(minus_epse_I2,2.5)) - (_a1*(4*minus_eps12e)*(minus_eps_tr))/(2*pow(minus_epse_I2,1.5)))*(minus_eps11e) + ((_a1*(4*minus_eps12e))/(2*pow(minus_epse_I2,0.5)*(minus_eps_tr)) - (3*_a3*(4*minus_eps12e)*(minus_eps_tr))/(2*pow(minus_epse_I2,1.5)))*(minus_eps_tr)))/3 + (B*(((3*_a3*(4*minus_eps12e)*pow(minus_eps_tr,3.0))/(2*pow(minus_epse_I2,2.5)) - (_a1*(4*minus_eps12e)*(minus_eps_tr))/(2*pow(minus_epse_I2,1.5)))*(minus_eps22e) + ((_a1*(4*minus_eps12e))/(2*pow(minus_epse_I2,0.5)*(minus_eps_tr)) - (3*_a3*(4*minus_eps12e)*(minus_eps_tr))/(2*pow(minus_epse_I2,1.5)))*(minus_eps_tr)))/3 - (2*(B - 1)*((gamma_damaged*(4*minus_eps12e))/(2*pow(minus_epse_I2,0.5)) - (gamma_damaged*(4*minus_eps12e)*(minus_eps11e)*(minus_eps_tr))/(2*pow(minus_epse_I2,1.5))))/3 + ((B - 1)*((gamma_damaged*(4*minus_eps12e))/(2*pow(minus_epse_I2,0.5)) - (gamma_damaged*(4*minus_eps12e)*(minus_eps22e)*(minus_eps_tr))/(2*pow(minus_epse_I2,1.5))))/3);
          jacobian(0,3) = pow(B,_m1)*_C_g*_dt*_m2*((B*((minus_eps22e)*(_a1/pow(minus_epse_I2,0.5) - (3*_a3*pow(minus_eps_tr,2.0))/pow(minus_epse_I2,1.5) + (3*_a3*(2*minus_eps33e)*pow(minus_eps_tr,3.0))/(2*pow(minus_epse_I2,2.5)) - (_a1*(2*minus_eps33e)*(minus_eps_tr))/(2*pow(minus_epse_I2,1.5))) - 2*_a2 + ((3*_a3)/pow(minus_epse_I2,0.5) - (_a1*pow(minus_epse_I2,0.5))/pow(minus_eps_tr,2.0) + (_a1*(2*minus_eps33e))/(2*pow(minus_epse_I2,0.5)*(minus_eps_tr)) - (3*_a3*(2*minus_eps33e)*(minus_eps_tr))/(2*pow(minus_epse_I2,1.5)))*(minus_eps_tr) + (3*_a3*(minus_eps_tr))/pow(minus_epse_I2,0.5) + (_a1*pow(minus_epse_I2,0.5))/(minus_eps_tr)))/3 - (2*B*((minus_eps11e)*(_a1/pow(minus_epse_I2,0.5) - (3*_a3*pow(minus_eps_tr,2.0))/pow(minus_epse_I2,1.5) + (3*_a3*(2*minus_eps33e)*pow(minus_eps_tr,3.0))/(2*pow(minus_epse_I2,2.5)) - (_a1*(2*minus_eps33e)*(minus_eps_tr))/(2*pow(minus_epse_I2,1.5))) - 2*_a2 + ((3*_a3)/pow(minus_epse_I2,0.5) - (_a1*pow(minus_epse_I2,0.5))/pow(minus_eps_tr,2.0) + (_a1*(2*minus_eps33e))/(2*pow(minus_epse_I2,0.5)*(minus_eps_tr)) - (3*_a3*(2*minus_eps33e)*(minus_eps_tr))/(2*pow(minus_epse_I2,1.5)))*(minus_eps_tr) + (3*_a3*(minus_eps_tr))/pow(minus_epse_I2,0.5) + (_a1*pow(minus_epse_I2,0.5))/(minus_eps_tr)))/3 - (2*(B - 1)*(lambda - ((gamma_damaged*pow(minus_epse_I2,0.5))/pow(minus_eps_tr,2.0) - (gamma_damaged*(2*minus_eps33e))/(2*pow(minus_epse_I2,0.5)*(minus_eps_tr)))*(minus_eps_tr) + (gamma_damaged/pow(minus_epse_I2,0.5) - (gamma_damaged*(2*minus_eps33e)*(minus_eps_tr))/(2*pow(minus_epse_I2,1.5)))*(minus_eps11e) + (gamma_damaged*pow(minus_epse_I2,0.5))/(minus_eps_tr)))/3 + ((B - 1)*(lambda - ((gamma_damaged*pow(minus_epse_I2,0.5))/pow(minus_eps_tr,2.0) - (gamma_damaged*(2*minus_eps33e))/(2*pow(minus_epse_I2,0.5)*(minus_eps_tr)))*(minus_eps_tr) + (gamma_damaged/pow(minus_epse_I2,0.5) - (gamma_damaged*(2*minus_eps33e)*(minus_eps_tr))/(2*pow(minus_epse_I2,1.5)))*(minus_eps22e) + (gamma_damaged*pow(minus_epse_I2,0.5))/(minus_eps_tr)))/3 + (nu*(B*((minus_eps11e)*(_a1/pow(minus_epse_I2,0.5) - (3*_a3*pow(minus_eps_tr,2.0))/pow(minus_epse_I2,1.5) + (3*_a3*(2*minus_eps33e)*pow(minus_eps_tr,3.0))/(2*pow(minus_epse_I2,2.5)) - (_a1*(2*minus_eps33e)*(minus_eps_tr))/(2*pow(minus_epse_I2,1.5))) - 2*_a2 + ((3*_a3)/pow(minus_epse_I2,0.5) - (_a1*pow(minus_epse_I2,0.5))/pow(minus_eps_tr,2.0) + (_a1*(2*minus_eps33e))/(2*pow(minus_epse_I2,0.5)*(minus_eps_tr)) - (3*_a3*(2*minus_eps33e)*(minus_eps_tr))/(2*pow(minus_epse_I2,1.5)))*(minus_eps_tr) + (3*_a3*(minus_eps_tr))/pow(minus_epse_I2,0.5) + (_a1*pow(minus_epse_I2,0.5))/(minus_eps_tr)) + B*((minus_eps22e)*(_a1/pow(minus_epse_I2,0.5) - (3*_a3*pow(minus_eps_tr,2.0))/pow(minus_epse_I2,1.5) + (3*_a3*(2*minus_eps33e)*pow(minus_eps_tr,3.0))/(2*pow(minus_epse_I2,2.5)) - (_a1*(2*minus_eps33e)*(minus_eps_tr))/(2*pow(minus_epse_I2,1.5))) - 2*_a2 + ((3*_a3)/pow(minus_epse_I2,0.5) - (_a1*pow(minus_epse_I2,0.5))/pow(minus_eps_tr,2.0) + (_a1*(2*minus_eps33e))/(2*pow(minus_epse_I2,0.5)*(minus_eps_tr)) - (3*_a3*(2*minus_eps33e)*(minus_eps_tr))/(2*pow(minus_epse_I2,1.5)))*(minus_eps_tr) + (3*_a3*(minus_eps_tr))/pow(minus_epse_I2,0.5) + (_a1*pow(minus_epse_I2,0.5))/(minus_eps_tr)) + (B - 1)*(lambda - ((gamma_damaged*pow(minus_epse_I2,0.5))/pow(minus_eps_tr,2.0) - (gamma_damaged*(2*minus_eps33e))/(2*pow(minus_epse_I2,0.5)*(minus_eps_tr)))*(minus_eps_tr) + (gamma_damaged/pow(minus_epse_I2,0.5) - (gamma_damaged*(2*minus_eps33e)*(minus_eps_tr))/(2*pow(minus_epse_I2,1.5)))*(minus_eps11e) + (gamma_damaged*pow(minus_epse_I2,0.5))/(minus_eps_tr)) + (B - 1)*(lambda - ((gamma_damaged*pow(minus_epse_I2,0.5))/pow(minus_eps_tr,2.0) - (gamma_damaged*(2*minus_eps33e))/(2*pow(minus_epse_I2,0.5)*(minus_eps_tr)))*(minus_eps_tr) + (gamma_damaged/pow(minus_epse_I2,0.5) - (gamma_damaged*(2*minus_eps33e)*(minus_eps_tr))/(2*pow(minus_epse_I2,1.5)))*(minus_eps22e) + (gamma_damaged*pow(minus_epse_I2,0.5))/(minus_eps_tr))))/3)*pow((B*((2*_a0 - (_a1*(minus_eps_tr))/pow(minus_epse_I2,0.5) + (_a3*pow(minus_eps_tr,3.0))/pow(minus_epse_I2,1.5))*(minus_eps22e) - ((3*_a3*(minus_eps_tr))/pow(minus_epse_I2,0.5) - 2*_a2 + (_a1*pow(minus_epse_I2,0.5))/(minus_eps_tr))*(minus_eps_tr)))/3 - (2*B*((2*_a0 - (_a1*(minus_eps_tr))/pow(minus_epse_I2,0.5) + (_a3*pow(minus_eps_tr,3.0))/pow(minus_epse_I2,1.5))*(minus_eps11e) - ((3*_a3*(minus_eps_tr))/pow(minus_epse_I2,0.5) - 2*_a2 + (_a1*pow(minus_epse_I2,0.5))/(minus_eps_tr))*(minus_eps_tr)))/3 + (nu*(B*((2*_a0 - (_a1*(minus_eps_tr))/pow(minus_epse_I2,0.5) + (_a3*pow(minus_eps_tr,3.0))/pow(minus_epse_I2,1.5))*(minus_eps11e) - ((3*_a3*(minus_eps_tr))/pow(minus_epse_I2,0.5) - 2*_a2 + (_a1*pow(minus_epse_I2,0.5))/(minus_eps_tr))*(minus_eps_tr)) + B*((2*_a0 - (_a1*(minus_eps_tr))/pow(minus_epse_I2,0.5) + (_a3*pow(minus_eps_tr,3.0))/pow(minus_epse_I2,1.5))*(minus_eps22e) - ((3*_a3*(minus_eps_tr))/pow(minus_epse_I2,0.5) - 2*_a2 + (_a1*pow(minus_epse_I2,0.5))/(minus_eps_tr))*(minus_eps_tr)) - (B - 1)*((2*shear_modulus + (gamma_damaged*(minus_eps_tr))/pow(minus_epse_I2,0.5))*(minus_eps11e) + (lambda + (gamma_damaged*pow(minus_epse_I2,0.5))/(minus_eps_tr))*(minus_eps_tr)) - (B - 1)*((2*shear_modulus + (gamma_damaged*(minus_eps_tr))/pow(minus_epse_I2,0.5))*(minus_eps22e) + (lambda + (gamma_damaged*pow(minus_epse_I2,0.5))/(minus_eps_tr))*(minus_eps_tr))))/3 + (2*(B - 1)*((2*shear_modulus + (gamma_damaged*(minus_eps_tr))/pow(minus_epse_I2,0.5))*(minus_eps11e) + (lambda + (gamma_damaged*pow(minus_epse_I2,0.5))/(minus_eps_tr))*(minus_eps_tr)))/3 - ((B - 1)*((2*shear_modulus + (gamma_damaged*(minus_eps_tr))/pow(minus_epse_I2,0.5))*(minus_eps22e) + (lambda + (gamma_damaged*pow(minus_epse_I2,0.5))/(minus_eps_tr))*(minus_eps_tr)))/3,_m2 - 1);
          jacobian(1,0) = pow(B,_m1)*_C_g*_dt*_m2*pow((B*((2*_a0 - (_a1*(minus_eps_tr))/pow(minus_epse_I2,0.5) + (_a3*pow(minus_eps_tr,3.0))/pow(minus_epse_I2,1.5))*(minus_eps11e) - ((3*_a3*(minus_eps_tr))/pow(minus_epse_I2,0.5) - 2*_a2 + (_a1*pow(minus_epse_I2,0.5))/(minus_eps_tr))*(minus_eps_tr)))/3 - (2*B*((2*_a0 - (_a1*(minus_eps_tr))/pow(minus_epse_I2,0.5) + (_a3*pow(minus_eps_tr,3.0))/pow(minus_epse_I2,1.5))*(minus_eps22e) - ((3*_a3*(minus_eps_tr))/pow(minus_epse_I2,0.5) - 2*_a2 + (_a1*pow(minus_epse_I2,0.5))/(minus_eps_tr))*(minus_eps_tr)))/3 + (nu*(B*((2*_a0 - (_a1*(minus_eps_tr))/pow(minus_epse_I2,0.5) + (_a3*pow(minus_eps_tr,3.0))/pow(minus_epse_I2,1.5))*(minus_eps11e) - ((3*_a3*(minus_eps_tr))/pow(minus_epse_I2,0.5) - 2*_a2 + (_a1*pow(minus_epse_I2,0.5))/(minus_eps_tr))*(minus_eps_tr)) + B*((2*_a0 - (_a1*(minus_eps_tr))/pow(minus_epse_I2,0.5) + (_a3*pow(minus_eps_tr,3.0))/pow(minus_epse_I2,1.5))*(minus_eps22e) - ((3*_a3*(minus_eps_tr))/pow(minus_epse_I2,0.5) - 2*_a2 + (_a1*pow(minus_epse_I2,0.5))/(minus_eps_tr))*(minus_eps_tr)) - (B - 1)*((2*shear_modulus + (gamma_damaged*(minus_eps_tr))/pow(minus_epse_I2,0.5))*(minus_eps11e) + (lambda + (gamma_damaged*pow(minus_epse_I2,0.5))/(minus_eps_tr))*(minus_eps_tr)) - (B - 1)*((2*shear_modulus + (gamma_damaged*(minus_eps_tr))/pow(minus_epse_I2,0.5))*(minus_eps22e) + (lambda + (gamma_damaged*pow(minus_epse_I2,0.5))/(minus_eps_tr))*(minus_eps_tr))))/3 - ((B - 1)*((2*shear_modulus + (gamma_damaged*(minus_eps_tr))/pow(minus_epse_I2,0.5))*(minus_eps11e) + (lambda + (gamma_damaged*pow(minus_epse_I2,0.5))/(minus_eps_tr))*(minus_eps_tr)))/3 + (2*(B - 1)*((2*shear_modulus + (gamma_damaged*(minus_eps_tr))/pow(minus_epse_I2,0.5))*(minus_eps22e) + (lambda + (gamma_damaged*pow(minus_epse_I2,0.5))/(minus_eps_tr))*(minus_eps_tr)))/3,_m2 - 1)*((nu*(B*((minus_eps22e)*(_a1/pow(minus_epse_I2,0.5) - (3*_a3*pow(minus_eps_tr,2.0))/pow(minus_epse_I2,1.5) + (3*_a3*(2*minus_eps11e)*pow(minus_eps_tr,3.0))/(2*pow(minus_epse_I2,2.5)) - (_a1*(2*minus_eps11e)*(minus_eps_tr))/(2*pow(minus_epse_I2,1.5))) - 2*_a2 + ((3*_a3)/pow(minus_epse_I2,0.5) - (_a1*pow(minus_epse_I2,0.5))/pow(minus_eps_tr,2.0) + (_a1*(2*minus_eps11e))/(2*pow(minus_epse_I2,0.5)*(minus_eps_tr)) - (3*_a3*(2*minus_eps11e)*(minus_eps_tr))/(2*pow(minus_epse_I2,1.5)))*(minus_eps_tr) + (3*_a3*(minus_eps_tr))/pow(minus_epse_I2,0.5) + (_a1*pow(minus_epse_I2,0.5))/(minus_eps_tr)) + (B - 1)*(lambda - ((gamma_damaged*pow(minus_epse_I2,0.5))/pow(minus_eps_tr,2.0) - (gamma_damaged*(2*minus_eps11e))/(2*pow(minus_epse_I2,0.5)*(minus_eps_tr)))*(minus_eps_tr) + (gamma_damaged/pow(minus_epse_I2,0.5) - (gamma_damaged*(2*minus_eps11e)*(minus_eps_tr))/(2*pow(minus_epse_I2,1.5)))*(minus_eps22e) + (gamma_damaged*pow(minus_epse_I2,0.5))/(minus_eps_tr)) + (B - 1)*(lambda + 2*shear_modulus - ((gamma_damaged*pow(minus_epse_I2,0.5))/pow(minus_eps_tr,2.0) - (gamma_damaged*(2*minus_eps11e))/(2*pow(minus_epse_I2,0.5)*(minus_eps_tr)))*(minus_eps_tr) + (gamma_damaged/pow(minus_epse_I2,0.5) - (gamma_damaged*(2*minus_eps11e)*(minus_eps_tr))/(2*pow(minus_epse_I2,1.5)))*(minus_eps11e) + (gamma_damaged*(minus_eps_tr))/pow(minus_epse_I2,0.5) + (gamma_damaged*pow(minus_epse_I2,0.5))/(minus_eps_tr)) + B*((minus_eps11e)*(_a1/pow(minus_epse_I2,0.5) - (3*_a3*pow(minus_eps_tr,2.0))/pow(minus_epse_I2,1.5) + (3*_a3*(2*minus_eps11e)*pow(minus_eps_tr,3.0))/(2*pow(minus_epse_I2,2.5)) - (_a1*(2*minus_eps11e)*(minus_eps_tr))/(2*pow(minus_epse_I2,1.5))) - 2*_a2 - 2*_a0 + ((3*_a3)/pow(minus_epse_I2,0.5) - (_a1*pow(minus_epse_I2,0.5))/pow(minus_eps_tr,2.0) + (_a1*(2*minus_eps11e))/(2*pow(minus_epse_I2,0.5)*(minus_eps_tr)) - (3*_a3*(2*minus_eps11e)*(minus_eps_tr))/(2*pow(minus_epse_I2,1.5)))*(minus_eps_tr) + (_a1*(minus_eps_tr))/pow(minus_epse_I2,0.5) + (3*_a3*(minus_eps_tr))/pow(minus_epse_I2,0.5) + (_a1*pow(minus_epse_I2,0.5))/(minus_eps_tr) - (_a3*pow(minus_eps_tr,3.0))/pow(minus_epse_I2,1.5))))/3 - (2*B*((minus_eps22e)*(_a1/pow(minus_epse_I2,0.5) - (3*_a3*pow(minus_eps_tr,2.0))/pow(minus_epse_I2,1.5) + (3*_a3*(2*minus_eps11e)*pow(minus_eps_tr,3.0))/(2*pow(minus_epse_I2,2.5)) - (_a1*(2*minus_eps11e)*(minus_eps_tr))/(2*pow(minus_epse_I2,1.5))) - 2*_a2 + ((3*_a3)/pow(minus_epse_I2,0.5) - (_a1*pow(minus_epse_I2,0.5))/pow(minus_eps_tr,2.0) + (_a1*(2*minus_eps11e))/(2*pow(minus_epse_I2,0.5)*(minus_eps_tr)) - (3*_a3*(2*minus_eps11e)*(minus_eps_tr))/(2*pow(minus_epse_I2,1.5)))*(minus_eps_tr) + (3*_a3*(minus_eps_tr))/pow(minus_epse_I2,0.5) + (_a1*pow(minus_epse_I2,0.5))/(minus_eps_tr)))/3 - (2*(B - 1)*(lambda - ((gamma_damaged*pow(minus_epse_I2,0.5))/pow(minus_eps_tr,2.0) - (gamma_damaged*(2*minus_eps11e))/(2*pow(minus_epse_I2,0.5)*(minus_eps_tr)))*(minus_eps_tr) + (gamma_damaged/pow(minus_epse_I2,0.5) - (gamma_damaged*(2*minus_eps11e)*(minus_eps_tr))/(2*pow(minus_epse_I2,1.5)))*(minus_eps22e) + (gamma_damaged*pow(minus_epse_I2,0.5))/(minus_eps_tr)))/3 + ((B - 1)*(lambda + 2*shear_modulus - ((gamma_damaged*pow(minus_epse_I2,0.5))/pow(minus_eps_tr,2.0) - (gamma_damaged*(2*minus_eps11e))/(2*pow(minus_epse_I2,0.5)*(minus_eps_tr)))*(minus_eps_tr) + (gamma_damaged/pow(minus_epse_I2,0.5) - (gamma_damaged*(2*minus_eps11e)*(minus_eps_tr))/(2*pow(minus_epse_I2,1.5)))*(minus_eps11e) + (gamma_damaged*(minus_eps_tr))/pow(minus_epse_I2,0.5) + (gamma_damaged*pow(minus_epse_I2,0.5))/(minus_eps_tr)))/3 + (B*((minus_eps11e)*(_a1/pow(minus_epse_I2,0.5) - (3*_a3*pow(minus_eps_tr,2.0))/pow(minus_epse_I2,1.5) + (3*_a3*(2*minus_eps11e)*pow(minus_eps_tr,3.0))/(2*pow(minus_epse_I2,2.5)) - (_a1*(2*minus_eps11e)*(minus_eps_tr))/(2*pow(minus_epse_I2,1.5))) - 2*_a2 - 2*_a0 + ((3*_a3)/pow(minus_epse_I2,0.5) - (_a1*pow(minus_epse_I2,0.5))/pow(minus_eps_tr,2.0) + (_a1*(2*minus_eps11e))/(2*pow(minus_epse_I2,0.5)*(minus_eps_tr)) - (3*_a3*(2*minus_eps11e)*(minus_eps_tr))/(2*pow(minus_epse_I2,1.5)))*(minus_eps_tr) + (_a1*(minus_eps_tr))/pow(minus_epse_I2,0.5) + (3*_a3*(minus_eps_tr))/pow(minus_epse_I2,0.5) + (_a1*pow(minus_epse_I2,0.5))/(minus_eps_tr) - (_a3*pow(minus_eps_tr,3.0))/pow(minus_epse_I2,1.5)))/3);
          jacobian(1,1) = pow(B,_m1)*_C_g*_dt*_m2*pow((B*((2*_a0 - (_a1*(minus_eps_tr))/pow(minus_epse_I2,0.5) + (_a3*pow(minus_eps_tr,3.0))/pow(minus_epse_I2,1.5))*(minus_eps11e) - ((3*_a3*(minus_eps_tr))/pow(minus_epse_I2,0.5) - 2*_a2 + (_a1*pow(minus_epse_I2,0.5))/(minus_eps_tr))*(minus_eps_tr)))/3 - (2*B*((2*_a0 - (_a1*(minus_eps_tr))/pow(minus_epse_I2,0.5) + (_a3*pow(minus_eps_tr,3.0))/pow(minus_epse_I2,1.5))*(minus_eps22e) - ((3*_a3*(minus_eps_tr))/pow(minus_epse_I2,0.5) - 2*_a2 + (_a1*pow(minus_epse_I2,0.5))/(minus_eps_tr))*(minus_eps_tr)))/3 + (nu*(B*((2*_a0 - (_a1*(minus_eps_tr))/pow(minus_epse_I2,0.5) + (_a3*pow(minus_eps_tr,3.0))/pow(minus_epse_I2,1.5))*(minus_eps11e) - ((3*_a3*(minus_eps_tr))/pow(minus_epse_I2,0.5) - 2*_a2 + (_a1*pow(minus_epse_I2,0.5))/(minus_eps_tr))*(minus_eps_tr)) + B*((2*_a0 - (_a1*(minus_eps_tr))/pow(minus_epse_I2,0.5) + (_a3*pow(minus_eps_tr,3.0))/pow(minus_epse_I2,1.5))*(minus_eps22e) - ((3*_a3*(minus_eps_tr))/pow(minus_epse_I2,0.5) - 2*_a2 + (_a1*pow(minus_epse_I2,0.5))/(minus_eps_tr))*(minus_eps_tr)) - (B - 1)*((2*shear_modulus + (gamma_damaged*(minus_eps_tr))/pow(minus_epse_I2,0.5))*(minus_eps11e) + (lambda + (gamma_damaged*pow(minus_epse_I2,0.5))/(minus_eps_tr))*(minus_eps_tr)) - (B - 1)*((2*shear_modulus + (gamma_damaged*(minus_eps_tr))/pow(minus_epse_I2,0.5))*(minus_eps22e) + (lambda + (gamma_damaged*pow(minus_epse_I2,0.5))/(minus_eps_tr))*(minus_eps_tr))))/3 - ((B - 1)*((2*shear_modulus + (gamma_damaged*(minus_eps_tr))/pow(minus_epse_I2,0.5))*(minus_eps11e) + (lambda + (gamma_damaged*pow(minus_epse_I2,0.5))/(minus_eps_tr))*(minus_eps_tr)))/3 + (2*(B - 1)*((2*shear_modulus + (gamma_damaged*(minus_eps_tr))/pow(minus_epse_I2,0.5))*(minus_eps22e) + (lambda + (gamma_damaged*pow(minus_epse_I2,0.5))/(minus_eps_tr))*(minus_eps_tr)))/3,_m2 - 1)*((B*((minus_eps11e)*(_a1/pow(minus_epse_I2,0.5) - (3*_a3*pow(minus_eps_tr,2.0))/pow(minus_epse_I2,1.5) + (3*_a3*(2*minus_eps22e)*pow(minus_eps_tr,3.0))/(2*pow(minus_epse_I2,2.5)) - (_a1*(2*minus_eps22e)*(minus_eps_tr))/(2*pow(minus_epse_I2,1.5))) - 2*_a2 + ((3*_a3)/pow(minus_epse_I2,0.5) - (_a1*pow(minus_epse_I2,0.5))/pow(minus_eps_tr,2.0) + (_a1*(2*minus_eps22e))/(2*pow(minus_epse_I2,0.5)*(minus_eps_tr)) - (3*_a3*(2*minus_eps22e)*(minus_eps_tr))/(2*pow(minus_epse_I2,1.5)))*(minus_eps_tr) + (3*_a3*(minus_eps_tr))/pow(minus_epse_I2,0.5) + (_a1*pow(minus_epse_I2,0.5))/(minus_eps_tr)))/3 + (nu*(B*((minus_eps11e)*(_a1/pow(minus_epse_I2,0.5) - (3*_a3*pow(minus_eps_tr,2.0))/pow(minus_epse_I2,1.5) + (3*_a3*(2*minus_eps22e)*pow(minus_eps_tr,3.0))/(2*pow(minus_epse_I2,2.5)) - (_a1*(2*minus_eps22e)*(minus_eps_tr))/(2*pow(minus_epse_I2,1.5))) - 2*_a2 + ((3*_a3)/pow(minus_epse_I2,0.5) - (_a1*pow(minus_epse_I2,0.5))/pow(minus_eps_tr,2.0) + (_a1*(2*minus_eps22e))/(2*pow(minus_epse_I2,0.5)*(minus_eps_tr)) - (3*_a3*(2*minus_eps22e)*(minus_eps_tr))/(2*pow(minus_epse_I2,1.5)))*(minus_eps_tr) + (3*_a3*(minus_eps_tr))/pow(minus_epse_I2,0.5) + (_a1*pow(minus_epse_I2,0.5))/(minus_eps_tr)) + (B - 1)*(lambda - ((gamma_damaged*pow(minus_epse_I2,0.5))/pow(minus_eps_tr,2.0) - (gamma_damaged*(2*minus_eps22e))/(2*pow(minus_epse_I2,0.5)*(minus_eps_tr)))*(minus_eps_tr) + (gamma_damaged/pow(minus_epse_I2,0.5) - (gamma_damaged*(2*minus_eps22e)*(minus_eps_tr))/(2*pow(minus_epse_I2,1.5)))*(minus_eps11e) + (gamma_damaged*pow(minus_epse_I2,0.5))/(minus_eps_tr)) + (B - 1)*(lambda + 2*shear_modulus - ((gamma_damaged*pow(minus_epse_I2,0.5))/pow(minus_eps_tr,2.0) - (gamma_damaged*(2*minus_eps22e))/(2*pow(minus_epse_I2,0.5)*(minus_eps_tr)))*(minus_eps_tr) + (gamma_damaged/pow(minus_epse_I2,0.5) - (gamma_damaged*(2*minus_eps22e)*(minus_eps_tr))/(2*pow(minus_epse_I2,1.5)))*(minus_eps22e) + (gamma_damaged*(minus_eps_tr))/pow(minus_epse_I2,0.5) + (gamma_damaged*pow(minus_epse_I2,0.5))/(minus_eps_tr)) + B*((minus_eps22e)*(_a1/pow(minus_epse_I2,0.5) - (3*_a3*pow(minus_eps_tr,2.0))/pow(minus_epse_I2,1.5) + (3*_a3*(2*minus_eps22e)*pow(minus_eps_tr,3.0))/(2*pow(minus_epse_I2,2.5)) - (_a1*(2*minus_eps22e)*(minus_eps_tr))/(2*pow(minus_epse_I2,1.5))) - 2*_a2 - 2*_a0 + ((3*_a3)/pow(minus_epse_I2,0.5) - (_a1*pow(minus_epse_I2,0.5))/pow(minus_eps_tr,2.0) + (_a1*(2*minus_eps22e))/(2*pow(minus_epse_I2,0.5)*(minus_eps_tr)) - (3*_a3*(2*minus_eps22e)*(minus_eps_tr))/(2*pow(minus_epse_I2,1.5)))*(minus_eps_tr) + (_a1*(minus_eps_tr))/pow(minus_epse_I2,0.5) + (3*_a3*(minus_eps_tr))/pow(minus_epse_I2,0.5) + (_a1*pow(minus_epse_I2,0.5))/(minus_eps_tr) - (_a3*pow(minus_eps_tr,3.0))/pow(minus_epse_I2,1.5))))/3 + ((B - 1)*(lambda - ((gamma_damaged*pow(minus_epse_I2,0.5))/pow(minus_eps_tr,2.0) - (gamma_damaged*(2*minus_eps22e))/(2*pow(minus_epse_I2,0.5)*(minus_eps_tr)))*(minus_eps_tr) + (gamma_damaged/pow(minus_epse_I2,0.5) - (gamma_damaged*(2*minus_eps22e)*(minus_eps_tr))/(2*pow(minus_epse_I2,1.5)))*(minus_eps11e) + (gamma_damaged*pow(minus_epse_I2,0.5))/(minus_eps_tr)))/3 - (2*(B - 1)*(lambda + 2*shear_modulus - ((gamma_damaged*pow(minus_epse_I2,0.5))/pow(minus_eps_tr,2.0) - (gamma_damaged*(2*minus_eps22e))/(2*pow(minus_epse_I2,0.5)*(minus_eps_tr)))*(minus_eps_tr) + (gamma_damaged/pow(minus_epse_I2,0.5) - (gamma_damaged*(2*minus_eps22e)*(minus_eps_tr))/(2*pow(minus_epse_I2,1.5)))*(minus_eps22e) + (gamma_damaged*(minus_eps_tr))/pow(minus_epse_I2,0.5) + (gamma_damaged*pow(minus_epse_I2,0.5))/(minus_eps_tr)))/3 - (2*B*((minus_eps22e)*(_a1/pow(minus_epse_I2,0.5) - (3*_a3*pow(minus_eps_tr,2.0))/pow(minus_epse_I2,1.5) + (3*_a3*(2*minus_eps22e)*pow(minus_eps_tr,3.0))/(2*pow(minus_epse_I2,2.5)) - (_a1*(2*minus_eps22e)*(minus_eps_tr))/(2*pow(minus_epse_I2,1.5))) - 2*_a2 - 2*_a0 + ((3*_a3)/pow(minus_epse_I2,0.5) - (_a1*pow(minus_epse_I2,0.5))/pow(minus_eps_tr,2.0) + (_a1*(2*minus_eps22e))/(2*pow(minus_epse_I2,0.5)*(minus_eps_tr)) - (3*_a3*(2*minus_eps22e)*(minus_eps_tr))/(2*pow(minus_epse_I2,1.5)))*(minus_eps_tr) + (_a1*(minus_eps_tr))/pow(minus_epse_I2,0.5) + (3*_a3*(minus_eps_tr))/pow(minus_epse_I2,0.5) + (_a1*pow(minus_epse_I2,0.5))/(minus_eps_tr) - (_a3*pow(minus_eps_tr,3.0))/pow(minus_epse_I2,1.5)))/3) + 1;
          jacobian(1,2) = pow(B,_m1)*_C_g*_dt*_m2*pow((B*((2*_a0 - (_a1*(minus_eps_tr))/pow(minus_epse_I2,0.5) + (_a3*pow(minus_eps_tr,3.0))/pow(minus_epse_I2,1.5))*(minus_eps11e) - ((3*_a3*(minus_eps_tr))/pow(minus_epse_I2,0.5) - 2*_a2 + (_a1*pow(minus_epse_I2,0.5))/(minus_eps_tr))*(minus_eps_tr)))/3 - (2*B*((2*_a0 - (_a1*(minus_eps_tr))/pow(minus_epse_I2,0.5) + (_a3*pow(minus_eps_tr,3.0))/pow(minus_epse_I2,1.5))*(minus_eps22e) - ((3*_a3*(minus_eps_tr))/pow(minus_epse_I2,0.5) - 2*_a2 + (_a1*pow(minus_epse_I2,0.5))/(minus_eps_tr))*(minus_eps_tr)))/3 + (nu*(B*((2*_a0 - (_a1*(minus_eps_tr))/pow(minus_epse_I2,0.5) + (_a3*pow(minus_eps_tr,3.0))/pow(minus_epse_I2,1.5))*(minus_eps11e) - ((3*_a3*(minus_eps_tr))/pow(minus_epse_I2,0.5) - 2*_a2 + (_a1*pow(minus_epse_I2,0.5))/(minus_eps_tr))*(minus_eps_tr)) + B*((2*_a0 - (_a1*(minus_eps_tr))/pow(minus_epse_I2,0.5) + (_a3*pow(minus_eps_tr,3.0))/pow(minus_epse_I2,1.5))*(minus_eps22e) - ((3*_a3*(minus_eps_tr))/pow(minus_epse_I2,0.5) - 2*_a2 + (_a1*pow(minus_epse_I2,0.5))/(minus_eps_tr))*(minus_eps_tr)) - (B - 1)*((2*shear_modulus + (gamma_damaged*(minus_eps_tr))/pow(minus_epse_I2,0.5))*(minus_eps11e) + (lambda + (gamma_damaged*pow(minus_epse_I2,0.5))/(minus_eps_tr))*(minus_eps_tr)) - (B - 1)*((2*shear_modulus + (gamma_damaged*(minus_eps_tr))/pow(minus_epse_I2,0.5))*(minus_eps22e) + (lambda + (gamma_damaged*pow(minus_epse_I2,0.5))/(minus_eps_tr))*(minus_eps_tr))))/3 - ((B - 1)*((2*shear_modulus + (gamma_damaged*(minus_eps_tr))/pow(minus_epse_I2,0.5))*(minus_eps11e) + (lambda + (gamma_damaged*pow(minus_epse_I2,0.5))/(minus_eps_tr))*(minus_eps_tr)))/3 + (2*(B - 1)*((2*shear_modulus + (gamma_damaged*(minus_eps_tr))/pow(minus_epse_I2,0.5))*(minus_eps22e) + (lambda + (gamma_damaged*pow(minus_epse_I2,0.5))/(minus_eps_tr))*(minus_eps_tr)))/3,_m2 - 1)*((nu*(B*(((3*_a3*(4*minus_eps12e)*pow(minus_eps_tr,3.0))/(2*pow(minus_epse_I2,2.5)) - (_a1*(4*minus_eps12e)*(minus_eps_tr))/(2*pow(minus_epse_I2,1.5)))*(minus_eps11e) + ((_a1*(4*minus_eps12e))/(2*pow(minus_epse_I2,0.5)*(minus_eps_tr)) - (3*_a3*(4*minus_eps12e)*(minus_eps_tr))/(2*pow(minus_epse_I2,1.5)))*(minus_eps_tr)) + B*(((3*_a3*(4*minus_eps12e)*pow(minus_eps_tr,3.0))/(2*pow(minus_epse_I2,2.5)) - (_a1*(4*minus_eps12e)*(minus_eps_tr))/(2*pow(minus_epse_I2,1.5)))*(minus_eps22e) + ((_a1*(4*minus_eps12e))/(2*pow(minus_epse_I2,0.5)*(minus_eps_tr)) - (3*_a3*(4*minus_eps12e)*(minus_eps_tr))/(2*pow(minus_epse_I2,1.5)))*(minus_eps_tr)) + (B - 1)*((gamma_damaged*(4*minus_eps12e))/(2*pow(minus_epse_I2,0.5)) - (gamma_damaged*(4*minus_eps12e)*(minus_eps11e)*(minus_eps_tr))/(2*pow(minus_epse_I2,1.5))) + (B - 1)*((gamma_damaged*(4*minus_eps12e))/(2*pow(minus_epse_I2,0.5)) - (gamma_damaged*(4*minus_eps12e)*(minus_eps22e)*(minus_eps_tr))/(2*pow(minus_epse_I2,1.5)))))/3 + (B*(((3*_a3*(4*minus_eps12e)*pow(minus_eps_tr,3.0))/(2*pow(minus_epse_I2,2.5)) - (_a1*(4*minus_eps12e)*(minus_eps_tr))/(2*pow(minus_epse_I2,1.5)))*(minus_eps11e) + ((_a1*(4*minus_eps12e))/(2*pow(minus_epse_I2,0.5)*(minus_eps_tr)) - (3*_a3*(4*minus_eps12e)*(minus_eps_tr))/(2*pow(minus_epse_I2,1.5)))*(minus_eps_tr)))/3 - (2*B*(((3*_a3*(4*minus_eps12e)*pow(minus_eps_tr,3.0))/(2*pow(minus_epse_I2,2.5)) - (_a1*(4*minus_eps12e)*(minus_eps_tr))/(2*pow(minus_epse_I2,1.5)))*(minus_eps22e) + ((_a1*(4*minus_eps12e))/(2*pow(minus_epse_I2,0.5)*(minus_eps_tr)) - (3*_a3*(4*minus_eps12e)*(minus_eps_tr))/(2*pow(minus_epse_I2,1.5)))*(minus_eps_tr)))/3 + ((B - 1)*((gamma_damaged*(4*minus_eps12e))/(2*pow(minus_epse_I2,0.5)) - (gamma_damaged*(4*minus_eps12e)*(minus_eps11e)*(minus_eps_tr))/(2*pow(minus_epse_I2,1.5))))/3 - (2*(B - 1)*((gamma_damaged*(4*minus_eps12e))/(2*pow(minus_epse_I2,0.5)) - (gamma_damaged*(4*minus_eps12e)*(minus_eps22e)*(minus_eps_tr))/(2*pow(minus_epse_I2,1.5))))/3);
          jacobian(1,3) = pow(B,_m1)*_C_g*_dt*_m2*((B*((minus_eps11e)*(_a1/pow(minus_epse_I2,0.5) - (3*_a3*pow(minus_eps_tr,2.0))/pow(minus_epse_I2,1.5) + (3*_a3*(2*minus_eps33e)*pow(minus_eps_tr,3.0))/(2*pow(minus_epse_I2,2.5)) - (_a1*(2*minus_eps33e)*(minus_eps_tr))/(2*pow(minus_epse_I2,1.5))) - 2*_a2 + ((3*_a3)/pow(minus_epse_I2,0.5) - (_a1*pow(minus_epse_I2,0.5))/pow(minus_eps_tr,2.0) + (_a1*(2*minus_eps33e))/(2*pow(minus_epse_I2,0.5)*(minus_eps_tr)) - (3*_a3*(2*minus_eps33e)*(minus_eps_tr))/(2*pow(minus_epse_I2,1.5)))*(minus_eps_tr) + (3*_a3*(minus_eps_tr))/pow(minus_epse_I2,0.5) + (_a1*pow(minus_epse_I2,0.5))/(minus_eps_tr)))/3 - (2*B*((minus_eps22e)*(_a1/pow(minus_epse_I2,0.5) - (3*_a3*pow(minus_eps_tr,2.0))/pow(minus_epse_I2,1.5) + (3*_a3*(2*minus_eps33e)*pow(minus_eps_tr,3.0))/(2*pow(minus_epse_I2,2.5)) - (_a1*(2*minus_eps33e)*(minus_eps_tr))/(2*pow(minus_epse_I2,1.5))) - 2*_a2 + ((3*_a3)/pow(minus_epse_I2,0.5) - (_a1*pow(minus_epse_I2,0.5))/pow(minus_eps_tr,2.0) + (_a1*(2*minus_eps33e))/(2*pow(minus_epse_I2,0.5)*(minus_eps_tr)) - (3*_a3*(2*minus_eps33e)*(minus_eps_tr))/(2*pow(minus_epse_I2,1.5)))*(minus_eps_tr) + (3*_a3*(minus_eps_tr))/pow(minus_epse_I2,0.5) + (_a1*pow(minus_epse_I2,0.5))/(minus_eps_tr)))/3 + ((B - 1)*(lambda - ((gamma_damaged*pow(minus_epse_I2,0.5))/pow(minus_eps_tr,2.0) - (gamma_damaged*(2*minus_eps33e))/(2*pow(minus_epse_I2,0.5)*(minus_eps_tr)))*(minus_eps_tr) + (gamma_damaged/pow(minus_epse_I2,0.5) - (gamma_damaged*(2*minus_eps33e)*(minus_eps_tr))/(2*pow(minus_epse_I2,1.5)))*(minus_eps11e) + (gamma_damaged*pow(minus_epse_I2,0.5))/(minus_eps_tr)))/3 - (2*(B - 1)*(lambda - ((gamma_damaged*pow(minus_epse_I2,0.5))/pow(minus_eps_tr,2.0) - (gamma_damaged*(2*minus_eps33e))/(2*pow(minus_epse_I2,0.5)*(minus_eps_tr)))*(minus_eps_tr) + (gamma_damaged/pow(minus_epse_I2,0.5) - (gamma_damaged*(2*minus_eps33e)*(minus_eps_tr))/(2*pow(minus_epse_I2,1.5)))*(minus_eps22e) + (gamma_damaged*pow(minus_epse_I2,0.5))/(minus_eps_tr)))/3 + (nu*(B*((minus_eps11e)*(_a1/pow(minus_epse_I2,0.5) - (3*_a3*pow(minus_eps_tr,2.0))/pow(minus_epse_I2,1.5) + (3*_a3*(2*minus_eps33e)*pow(minus_eps_tr,3.0))/(2*pow(minus_epse_I2,2.5)) - (_a1*(2*minus_eps33e)*(minus_eps_tr))/(2*pow(minus_epse_I2,1.5))) - 2*_a2 + ((3*_a3)/pow(minus_epse_I2,0.5) - (_a1*pow(minus_epse_I2,0.5))/pow(minus_eps_tr,2.0) + (_a1*(2*minus_eps33e))/(2*pow(minus_epse_I2,0.5)*(minus_eps_tr)) - (3*_a3*(2*minus_eps33e)*(minus_eps_tr))/(2*pow(minus_epse_I2,1.5)))*(minus_eps_tr) + (3*_a3*(minus_eps_tr))/pow(minus_epse_I2,0.5) + (_a1*pow(minus_epse_I2,0.5))/(minus_eps_tr)) + B*((minus_eps22e)*(_a1/pow(minus_epse_I2,0.5) - (3*_a3*pow(minus_eps_tr,2.0))/pow(minus_epse_I2,1.5) + (3*_a3*(2*minus_eps33e)*pow(minus_eps_tr,3.0))/(2*pow(minus_epse_I2,2.5)) - (_a1*(2*minus_eps33e)*(minus_eps_tr))/(2*pow(minus_epse_I2,1.5))) - 2*_a2 + ((3*_a3)/pow(minus_epse_I2,0.5) - (_a1*pow(minus_epse_I2,0.5))/pow(minus_eps_tr,2.0) + (_a1*(2*minus_eps33e))/(2*pow(minus_epse_I2,0.5)*(minus_eps_tr)) - (3*_a3*(2*minus_eps33e)*(minus_eps_tr))/(2*pow(minus_epse_I2,1.5)))*(minus_eps_tr) + (3*_a3*(minus_eps_tr))/pow(minus_epse_I2,0.5) + (_a1*pow(minus_epse_I2,0.5))/(minus_eps_tr)) + (B - 1)*(lambda - ((gamma_damaged*pow(minus_epse_I2,0.5))/pow(minus_eps_tr,2.0) - (gamma_damaged*(2*minus_eps33e))/(2*pow(minus_epse_I2,0.5)*(minus_eps_tr)))*(minus_eps_tr) + (gamma_damaged/pow(minus_epse_I2,0.5) - (gamma_damaged*(2*minus_eps33e)*(minus_eps_tr))/(2*pow(minus_epse_I2,1.5)))*(minus_eps11e) + (gamma_damaged*pow(minus_epse_I2,0.5))/(minus_eps_tr)) + (B - 1)*(lambda - ((gamma_damaged*pow(minus_epse_I2,0.5))/pow(minus_eps_tr,2.0) - (gamma_damaged*(2*minus_eps33e))/(2*pow(minus_epse_I2,0.5)*(minus_eps_tr)))*(minus_eps_tr) + (gamma_damaged/pow(minus_epse_I2,0.5) - (gamma_damaged*(2*minus_eps33e)*(minus_eps_tr))/(2*pow(minus_epse_I2,1.5)))*(minus_eps22e) + (gamma_damaged*pow(minus_epse_I2,0.5))/(minus_eps_tr))))/3)*pow((B*((2*_a0 - (_a1*(minus_eps_tr))/pow(minus_epse_I2,0.5) + (_a3*pow(minus_eps_tr,3.0))/pow(minus_epse_I2,1.5))*(minus_eps11e) - ((3*_a3*(minus_eps_tr))/pow(minus_epse_I2,0.5) - 2*_a2 + (_a1*pow(minus_epse_I2,0.5))/(minus_eps_tr))*(minus_eps_tr)))/3 - (2*B*((2*_a0 - (_a1*(minus_eps_tr))/pow(minus_epse_I2,0.5) + (_a3*pow(minus_eps_tr,3.0))/pow(minus_epse_I2,1.5))*(minus_eps22e) - ((3*_a3*(minus_eps_tr))/pow(minus_epse_I2,0.5) - 2*_a2 + (_a1*pow(minus_epse_I2,0.5))/(minus_eps_tr))*(minus_eps_tr)))/3 + (nu*(B*((2*_a0 - (_a1*(minus_eps_tr))/pow(minus_epse_I2,0.5) + (_a3*pow(minus_eps_tr,3.0))/pow(minus_epse_I2,1.5))*(minus_eps11e) - ((3*_a3*(minus_eps_tr))/pow(minus_epse_I2,0.5) - 2*_a2 + (_a1*pow(minus_epse_I2,0.5))/(minus_eps_tr))*(minus_eps_tr)) + B*((2*_a0 - (_a1*(minus_eps_tr))/pow(minus_epse_I2,0.5) + (_a3*pow(minus_eps_tr,3.0))/pow(minus_epse_I2,1.5))*(minus_eps22e) - ((3*_a3*(minus_eps_tr))/pow(minus_epse_I2,0.5) - 2*_a2 + (_a1*pow(minus_epse_I2,0.5))/(minus_eps_tr))*(minus_eps_tr)) - (B - 1)*((2*shear_modulus + (gamma_damaged*(minus_eps_tr))/pow(minus_epse_I2,0.5))*(minus_eps11e) + (lambda + (gamma_damaged*pow(minus_epse_I2,0.5))/(minus_eps_tr))*(minus_eps_tr)) - (B - 1)*((2*shear_modulus + (gamma_damaged*(minus_eps_tr))/pow(minus_epse_I2,0.5))*(minus_eps22e) + (lambda + (gamma_damaged*pow(minus_epse_I2,0.5))/(minus_eps_tr))*(minus_eps_tr))))/3 - ((B - 1)*((2*shear_modulus + (gamma_damaged*(minus_eps_tr))/pow(minus_epse_I2,0.5))*(minus_eps11e) + (lambda + (gamma_damaged*pow(minus_epse_I2,0.5))/(minus_eps_tr))*(minus_eps_tr)))/3 + (2*(B - 1)*((2*shear_modulus + (gamma_damaged*(minus_eps_tr))/pow(minus_epse_I2,0.5))*(minus_eps22e) + (lambda + (gamma_damaged*pow(minus_epse_I2,0.5))/(minus_eps_tr))*(minus_eps_tr)))/3,_m2 - 1);
          jacobian(2,0) = -pow(B,_m1)*_C_g*_dt*_m2*pow((2*shear_modulus + (gamma_damaged*(minus_eps_tr))/pow(minus_epse_I2,0.5))*(B - 1)*(minus_eps12e) - B*(2*_a0 - (_a1*(minus_eps_tr))/pow(minus_epse_I2,0.5) + (_a3*pow(minus_eps_tr,3.0))/pow(minus_epse_I2,1.5))*(minus_eps12e),_m2 - 1)*((gamma_damaged/pow(minus_epse_I2,0.5) - (gamma_damaged*(2*minus_eps11e)*(minus_eps_tr))/(2*pow(minus_epse_I2,1.5)))*(B - 1)*(minus_eps12e) + B*(minus_eps12e)*(_a1/pow(minus_epse_I2,0.5) - (3*_a3*pow(minus_eps_tr,2.0))/pow(minus_epse_I2,1.5) + (3*_a3*(2*minus_eps11e)*pow(minus_eps_tr,3.0))/(2*pow(minus_epse_I2,2.5)) - (_a1*(2*minus_eps11e)*(minus_eps_tr))/(2*pow(minus_epse_I2,1.5))));
          jacobian(2,1) = -pow(B,_m1)*_C_g*_dt*_m2*pow((2*shear_modulus + (gamma_damaged*(minus_eps_tr))/pow(minus_epse_I2,0.5))*(B - 1)*(minus_eps12e) - B*(2*_a0 - (_a1*(minus_eps_tr))/pow(minus_epse_I2,0.5) + (_a3*pow(minus_eps_tr,3.0))/pow(minus_epse_I2,1.5))*(minus_eps12e),_m2 - 1)*((gamma_damaged/pow(minus_epse_I2,0.5) - (gamma_damaged*(2*minus_eps22e)*(minus_eps_tr))/(2*pow(minus_epse_I2,1.5)))*(B - 1)*(minus_eps12e) + B*(minus_eps12e)*(_a1/pow(minus_epse_I2,0.5) - (3*_a3*pow(minus_eps_tr,2.0))/pow(minus_epse_I2,1.5) + (3*_a3*(2*minus_eps22e)*pow(minus_eps_tr,3.0))/(2*pow(minus_epse_I2,2.5)) - (_a1*(2*minus_eps22e)*(minus_eps_tr))/(2*pow(minus_epse_I2,1.5))));
          jacobian(2,2) = 1 - pow(B,_m1)*_C_g*_dt*_m2*pow((2*shear_modulus + (gamma_damaged*(minus_eps_tr))/pow(minus_epse_I2,0.5))*(B - 1)*(minus_eps12e) - B*(2*_a0 - (_a1*(minus_eps_tr))/pow(minus_epse_I2,0.5) + (_a3*pow(minus_eps_tr,3.0))/pow(minus_epse_I2,1.5))*(minus_eps12e),_m2 - 1)*((2*shear_modulus + (gamma_damaged*(minus_eps_tr))/pow(minus_epse_I2,0.5))*(B - 1) - B*(2*_a0 - (_a1*(minus_eps_tr))/pow(minus_epse_I2,0.5) + (_a3*pow(minus_eps_tr,3.0))/pow(minus_epse_I2,1.5)) + B*((3*_a3*(4*minus_eps12e)*pow(minus_eps_tr,3.0))/(2*pow(minus_epse_I2,2.5)) - (_a1*(4*minus_eps12e)*(minus_eps_tr))/(2*pow(minus_epse_I2,1.5)))*(minus_eps12e) - (gamma_damaged*(B - 1)*(4*minus_eps12e)*(minus_eps12e)*(minus_eps_tr))/(2*pow(minus_epse_I2,1.5)));
          jacobian(2,3) = -pow(B,_m1)*_C_g*_dt*_m2*pow((2*shear_modulus + (gamma_damaged*(minus_eps_tr))/pow(minus_epse_I2,0.5))*(B - 1)*(minus_eps12e) - B*(2*_a0 - (_a1*(minus_eps_tr))/pow(minus_epse_I2,0.5) + (_a3*pow(minus_eps_tr,3.0))/pow(minus_epse_I2,1.5))*(minus_eps12e),_m2 - 1)*((gamma_damaged/pow(minus_epse_I2,0.5) - (gamma_damaged*(2*minus_eps33e)*(minus_eps_tr))/(2*pow(minus_epse_I2,1.5)))*(B - 1)*(minus_eps12e) + B*(minus_eps12e)*(_a1/pow(minus_epse_I2,0.5) - (3*_a3*pow(minus_eps_tr,2.0))/pow(minus_epse_I2,1.5) + (3*_a3*(2*minus_eps33e)*pow(minus_eps_tr,3.0))/(2*pow(minus_epse_I2,2.5)) - (_a1*(2*minus_eps33e)*(minus_eps_tr))/(2*pow(minus_epse_I2,1.5))));
          jacobian(3,0) = pow(B,_m1)*_C_g*_dt*_m2*pow((B*((2*_a0 - (_a1*(minus_eps_tr))/pow(minus_epse_I2,0.5) + (_a3*pow(minus_eps_tr,3.0))/pow(minus_epse_I2,1.5))*(minus_eps11e) - ((3*_a3*(minus_eps_tr))/pow(minus_epse_I2,0.5) - 2*_a2 + (_a1*pow(minus_epse_I2,0.5))/(minus_eps_tr))*(minus_eps_tr)))/3 - (2*B*((2*_a0 - (_a1*(minus_eps_tr))/pow(minus_epse_I2,0.5) + (_a3*pow(minus_eps_tr,3.0))/pow(minus_epse_I2,1.5))*(minus_eps22e) - ((3*_a3*(minus_eps_tr))/pow(minus_epse_I2,0.5) - 2*_a2 + (_a1*pow(minus_epse_I2,0.5))/(minus_eps_tr))*(minus_eps_tr)))/3 + (nu*(B*((2*_a0 - (_a1*(minus_eps_tr))/pow(minus_epse_I2,0.5) + (_a3*pow(minus_eps_tr,3.0))/pow(minus_epse_I2,1.5))*(minus_eps11e) - ((3*_a3*(minus_eps_tr))/pow(minus_epse_I2,0.5) - 2*_a2 + (_a1*pow(minus_epse_I2,0.5))/(minus_eps_tr))*(minus_eps_tr)) + B*((2*_a0 - (_a1*(minus_eps_tr))/pow(minus_epse_I2,0.5) + (_a3*pow(minus_eps_tr,3.0))/pow(minus_epse_I2,1.5))*(minus_eps22e) - ((3*_a3*(minus_eps_tr))/pow(minus_epse_I2,0.5) - 2*_a2 + (_a1*pow(minus_epse_I2,0.5))/(minus_eps_tr))*(minus_eps_tr)) - (B - 1)*((2*shear_modulus + (gamma_damaged*(minus_eps_tr))/pow(minus_epse_I2,0.5))*(minus_eps11e) + (lambda + (gamma_damaged*pow(minus_epse_I2,0.5))/(minus_eps_tr))*(minus_eps_tr)) - (B - 1)*((2*shear_modulus + (gamma_damaged*(minus_eps_tr))/pow(minus_epse_I2,0.5))*(minus_eps22e) + (lambda + (gamma_damaged*pow(minus_epse_I2,0.5))/(minus_eps_tr))*(minus_eps_tr))))/3 - ((B - 1)*((2*shear_modulus + (gamma_damaged*(minus_eps_tr))/pow(minus_epse_I2,0.5))*(minus_eps11e) + (lambda + (gamma_damaged*pow(minus_epse_I2,0.5))/(minus_eps_tr))*(minus_eps_tr)))/3 + (2*(B - 1)*((2*shear_modulus + (gamma_damaged*(minus_eps_tr))/pow(minus_epse_I2,0.5))*(minus_eps22e) + (lambda + (gamma_damaged*pow(minus_epse_I2,0.5))/(minus_eps_tr))*(minus_eps_tr)))/3,_m2 - 1)*((nu*(B*((minus_eps22e)*(_a1/pow(minus_epse_I2,0.5) - (3*_a3*pow(minus_eps_tr,2.0))/pow(minus_epse_I2,1.5) + (3*_a3*(2*minus_eps11e)*pow(minus_eps_tr,3.0))/(2*pow(minus_epse_I2,2.5)) - (_a1*(2*minus_eps11e)*(minus_eps_tr))/(2*pow(minus_epse_I2,1.5))) - 2*_a2 + ((3*_a3)/pow(minus_epse_I2,0.5) - (_a1*pow(minus_epse_I2,0.5))/pow(minus_eps_tr,2.0) + (_a1*(2*minus_eps11e))/(2*pow(minus_epse_I2,0.5)*(minus_eps_tr)) - (3*_a3*(2*minus_eps11e)*(minus_eps_tr))/(2*pow(minus_epse_I2,1.5)))*(minus_eps_tr) + (3*_a3*(minus_eps_tr))/pow(minus_epse_I2,0.5) + (_a1*pow(minus_epse_I2,0.5))/(minus_eps_tr)) + (B - 1)*(lambda - ((gamma_damaged*pow(minus_epse_I2,0.5))/pow(minus_eps_tr,2.0) - (gamma_damaged*(2*minus_eps11e))/(2*pow(minus_epse_I2,0.5)*(minus_eps_tr)))*(minus_eps_tr) + (gamma_damaged/pow(minus_epse_I2,0.5) - (gamma_damaged*(2*minus_eps11e)*(minus_eps_tr))/(2*pow(minus_epse_I2,1.5)))*(minus_eps22e) + (gamma_damaged*pow(minus_epse_I2,0.5))/(minus_eps_tr)) + (B - 1)*(lambda + 2*shear_modulus - ((gamma_damaged*pow(minus_epse_I2,0.5))/pow(minus_eps_tr,2.0) - (gamma_damaged*(2*minus_eps11e))/(2*pow(minus_epse_I2,0.5)*(minus_eps_tr)))*(minus_eps_tr) + (gamma_damaged/pow(minus_epse_I2,0.5) - (gamma_damaged*(2*minus_eps11e)*(minus_eps_tr))/(2*pow(minus_epse_I2,1.5)))*(minus_eps11e) + (gamma_damaged*(minus_eps_tr))/pow(minus_epse_I2,0.5) + (gamma_damaged*pow(minus_epse_I2,0.5))/(minus_eps_tr)) + B*((minus_eps11e)*(_a1/pow(minus_epse_I2,0.5) - (3*_a3*pow(minus_eps_tr,2.0))/pow(minus_epse_I2,1.5) + (3*_a3*(2*minus_eps11e)*pow(minus_eps_tr,3.0))/(2*pow(minus_epse_I2,2.5)) - (_a1*(2*minus_eps11e)*(minus_eps_tr))/(2*pow(minus_epse_I2,1.5))) - 2*_a2 - 2*_a0 + ((3*_a3)/pow(minus_epse_I2,0.5) - (_a1*pow(minus_epse_I2,0.5))/pow(minus_eps_tr,2.0) + (_a1*(2*minus_eps11e))/(2*pow(minus_epse_I2,0.5)*(minus_eps_tr)) - (3*_a3*(2*minus_eps11e)*(minus_eps_tr))/(2*pow(minus_epse_I2,1.5)))*(minus_eps_tr) + (_a1*(minus_eps_tr))/pow(minus_epse_I2,0.5) + (3*_a3*(minus_eps_tr))/pow(minus_epse_I2,0.5) + (_a1*pow(minus_epse_I2,0.5))/(minus_eps_tr) - (_a3*pow(minus_eps_tr,3.0))/pow(minus_epse_I2,1.5))))/3 - (2*B*((minus_eps22e)*(_a1/pow(minus_epse_I2,0.5) - (3*_a3*pow(minus_eps_tr,2.0))/pow(minus_epse_I2,1.5) + (3*_a3*(2*minus_eps11e)*pow(minus_eps_tr,3.0))/(2*pow(minus_epse_I2,2.5)) - (_a1*(2*minus_eps11e)*(minus_eps_tr))/(2*pow(minus_epse_I2,1.5))) - 2*_a2 + ((3*_a3)/pow(minus_epse_I2,0.5) - (_a1*pow(minus_epse_I2,0.5))/pow(minus_eps_tr,2.0) + (_a1*(2*minus_eps11e))/(2*pow(minus_epse_I2,0.5)*(minus_eps_tr)) - (3*_a3*(2*minus_eps11e)*(minus_eps_tr))/(2*pow(minus_epse_I2,1.5)))*(minus_eps_tr) + (3*_a3*(minus_eps_tr))/pow(minus_epse_I2,0.5) + (_a1*pow(minus_epse_I2,0.5))/(minus_eps_tr)))/3 - (2*(B - 1)*(lambda - ((gamma_damaged*pow(minus_epse_I2,0.5))/pow(minus_eps_tr,2.0) - (gamma_damaged*(2*minus_eps11e))/(2*pow(minus_epse_I2,0.5)*(minus_eps_tr)))*(minus_eps_tr) + (gamma_damaged/pow(minus_epse_I2,0.5) - (gamma_damaged*(2*minus_eps11e)*(minus_eps_tr))/(2*pow(minus_epse_I2,1.5)))*(minus_eps22e) + (gamma_damaged*pow(minus_epse_I2,0.5))/(minus_eps_tr)))/3 + ((B - 1)*(lambda + 2*shear_modulus - ((gamma_damaged*pow(minus_epse_I2,0.5))/pow(minus_eps_tr,2.0) - (gamma_damaged*(2*minus_eps11e))/(2*pow(minus_epse_I2,0.5)*(minus_eps_tr)))*(minus_eps_tr) + (gamma_damaged/pow(minus_epse_I2,0.5) - (gamma_damaged*(2*minus_eps11e)*(minus_eps_tr))/(2*pow(minus_epse_I2,1.5)))*(minus_eps11e) + (gamma_damaged*(minus_eps_tr))/pow(minus_epse_I2,0.5) + (gamma_damaged*pow(minus_epse_I2,0.5))/(minus_eps_tr)))/3 + (B*((minus_eps11e)*(_a1/pow(minus_epse_I2,0.5) - (3*_a3*pow(minus_eps_tr,2.0))/pow(minus_epse_I2,1.5) + (3*_a3*(2*minus_eps11e)*pow(minus_eps_tr,3.0))/(2*pow(minus_epse_I2,2.5)) - (_a1*(2*minus_eps11e)*(minus_eps_tr))/(2*pow(minus_epse_I2,1.5))) - 2*_a2 - 2*_a0 + ((3*_a3)/pow(minus_epse_I2,0.5) - (_a1*pow(minus_epse_I2,0.5))/pow(minus_eps_tr,2.0) + (_a1*(2*minus_eps11e))/(2*pow(minus_epse_I2,0.5)*(minus_eps_tr)) - (3*_a3*(2*minus_eps11e)*(minus_eps_tr))/(2*pow(minus_epse_I2,1.5)))*(minus_eps_tr) + (_a1*(minus_eps_tr))/pow(minus_epse_I2,0.5) + (3*_a3*(minus_eps_tr))/pow(minus_epse_I2,0.5) + (_a1*pow(minus_epse_I2,0.5))/(minus_eps_tr) - (_a3*pow(minus_eps_tr,3.0))/pow(minus_epse_I2,1.5)))/3);
          jacobian(3,1) = pow(B,_m1)*_C_g*_dt*_m2*pow((B*((2*_a0 - (_a1*(minus_eps_tr))/pow(minus_epse_I2,0.5) + (_a3*pow(minus_eps_tr,3.0))/pow(minus_epse_I2,1.5))*(minus_eps11e) - ((3*_a3*(minus_eps_tr))/pow(minus_epse_I2,0.5) - 2*_a2 + (_a1*pow(minus_epse_I2,0.5))/(minus_eps_tr))*(minus_eps_tr)))/3 - (2*B*((2*_a0 - (_a1*(minus_eps_tr))/pow(minus_epse_I2,0.5) + (_a3*pow(minus_eps_tr,3.0))/pow(minus_epse_I2,1.5))*(minus_eps22e) - ((3*_a3*(minus_eps_tr))/pow(minus_epse_I2,0.5) - 2*_a2 + (_a1*pow(minus_epse_I2,0.5))/(minus_eps_tr))*(minus_eps_tr)))/3 + (nu*(B*((2*_a0 - (_a1*(minus_eps_tr))/pow(minus_epse_I2,0.5) + (_a3*pow(minus_eps_tr,3.0))/pow(minus_epse_I2,1.5))*(minus_eps11e) - ((3*_a3*(minus_eps_tr))/pow(minus_epse_I2,0.5) - 2*_a2 + (_a1*pow(minus_epse_I2,0.5))/(minus_eps_tr))*(minus_eps_tr)) + B*((2*_a0 - (_a1*(minus_eps_tr))/pow(minus_epse_I2,0.5) + (_a3*pow(minus_eps_tr,3.0))/pow(minus_epse_I2,1.5))*(minus_eps22e) - ((3*_a3*(minus_eps_tr))/pow(minus_epse_I2,0.5) - 2*_a2 + (_a1*pow(minus_epse_I2,0.5))/(minus_eps_tr))*(minus_eps_tr)) - (B - 1)*((2*shear_modulus + (gamma_damaged*(minus_eps_tr))/pow(minus_epse_I2,0.5))*(minus_eps11e) + (lambda + (gamma_damaged*pow(minus_epse_I2,0.5))/(minus_eps_tr))*(minus_eps_tr)) - (B - 1)*((2*shear_modulus + (gamma_damaged*(minus_eps_tr))/pow(minus_epse_I2,0.5))*(minus_eps22e) + (lambda + (gamma_damaged*pow(minus_epse_I2,0.5))/(minus_eps_tr))*(minus_eps_tr))))/3 - ((B - 1)*((2*shear_modulus + (gamma_damaged*(minus_eps_tr))/pow(minus_epse_I2,0.5))*(minus_eps11e) + (lambda + (gamma_damaged*pow(minus_epse_I2,0.5))/(minus_eps_tr))*(minus_eps_tr)))/3 + (2*(B - 1)*((2*shear_modulus + (gamma_damaged*(minus_eps_tr))/pow(minus_epse_I2,0.5))*(minus_eps22e) + (lambda + (gamma_damaged*pow(minus_epse_I2,0.5))/(minus_eps_tr))*(minus_eps_tr)))/3,_m2 - 1)*((B*((minus_eps11e)*(_a1/pow(minus_epse_I2,0.5) - (3*_a3*pow(minus_eps_tr,2.0))/pow(minus_epse_I2,1.5) + (3*_a3*(2*minus_eps22e)*pow(minus_eps_tr,3.0))/(2*pow(minus_epse_I2,2.5)) - (_a1*(2*minus_eps22e)*(minus_eps_tr))/(2*pow(minus_epse_I2,1.5))) - 2*_a2 + ((3*_a3)/pow(minus_epse_I2,0.5) - (_a1*pow(minus_epse_I2,0.5))/pow(minus_eps_tr,2.0) + (_a1*(2*minus_eps22e))/(2*pow(minus_epse_I2,0.5)*(minus_eps_tr)) - (3*_a3*(2*minus_eps22e)*(minus_eps_tr))/(2*pow(minus_epse_I2,1.5)))*(minus_eps_tr) + (3*_a3*(minus_eps_tr))/pow(minus_epse_I2,0.5) + (_a1*pow(minus_epse_I2,0.5))/(minus_eps_tr)))/3 + (nu*(B*((minus_eps11e)*(_a1/pow(minus_epse_I2,0.5) - (3*_a3*pow(minus_eps_tr,2.0))/pow(minus_epse_I2,1.5) + (3*_a3*(2*minus_eps22e)*pow(minus_eps_tr,3.0))/(2*pow(minus_epse_I2,2.5)) - (_a1*(2*minus_eps22e)*(minus_eps_tr))/(2*pow(minus_epse_I2,1.5))) - 2*_a2 + ((3*_a3)/pow(minus_epse_I2,0.5) - (_a1*pow(minus_epse_I2,0.5))/pow(minus_eps_tr,2.0) + (_a1*(2*minus_eps22e))/(2*pow(minus_epse_I2,0.5)*(minus_eps_tr)) - (3*_a3*(2*minus_eps22e)*(minus_eps_tr))/(2*pow(minus_epse_I2,1.5)))*(minus_eps_tr) + (3*_a3*(minus_eps_tr))/pow(minus_epse_I2,0.5) + (_a1*pow(minus_epse_I2,0.5))/(minus_eps_tr)) + (B - 1)*(lambda - ((gamma_damaged*pow(minus_epse_I2,0.5))/pow(minus_eps_tr,2.0) - (gamma_damaged*(2*minus_eps22e))/(2*pow(minus_epse_I2,0.5)*(minus_eps_tr)))*(minus_eps_tr) + (gamma_damaged/pow(minus_epse_I2,0.5) - (gamma_damaged*(2*minus_eps22e)*(minus_eps_tr))/(2*pow(minus_epse_I2,1.5)))*(minus_eps11e) + (gamma_damaged*pow(minus_epse_I2,0.5))/(minus_eps_tr)) + (B - 1)*(lambda + 2*shear_modulus - ((gamma_damaged*pow(minus_epse_I2,0.5))/pow(minus_eps_tr,2.0) - (gamma_damaged*(2*minus_eps22e))/(2*pow(minus_epse_I2,0.5)*(minus_eps_tr)))*(minus_eps_tr) + (gamma_damaged/pow(minus_epse_I2,0.5) - (gamma_damaged*(2*minus_eps22e)*(minus_eps_tr))/(2*pow(minus_epse_I2,1.5)))*(minus_eps22e) + (gamma_damaged*(minus_eps_tr))/pow(minus_epse_I2,0.5) + (gamma_damaged*pow(minus_epse_I2,0.5))/(minus_eps_tr)) + B*((minus_eps22e)*(_a1/pow(minus_epse_I2,0.5) - (3*_a3*pow(minus_eps_tr,2.0))/pow(minus_epse_I2,1.5) + (3*_a3*(2*minus_eps22e)*pow(minus_eps_tr,3.0))/(2*pow(minus_epse_I2,2.5)) - (_a1*(2*minus_eps22e)*(minus_eps_tr))/(2*pow(minus_epse_I2,1.5))) - 2*_a2 - 2*_a0 + ((3*_a3)/pow(minus_epse_I2,0.5) - (_a1*pow(minus_epse_I2,0.5))/pow(minus_eps_tr,2.0) + (_a1*(2*minus_eps22e))/(2*pow(minus_epse_I2,0.5)*(minus_eps_tr)) - (3*_a3*(2*minus_eps22e)*(minus_eps_tr))/(2*pow(minus_epse_I2,1.5)))*(minus_eps_tr) + (_a1*(minus_eps_tr))/pow(minus_epse_I2,0.5) + (3*_a3*(minus_eps_tr))/pow(minus_epse_I2,0.5) + (_a1*pow(minus_epse_I2,0.5))/(minus_eps_tr) - (_a3*pow(minus_eps_tr,3.0))/pow(minus_epse_I2,1.5))))/3 + ((B - 1)*(lambda - ((gamma_damaged*pow(minus_epse_I2,0.5))/pow(minus_eps_tr,2.0) - (gamma_damaged*(2*minus_eps22e))/(2*pow(minus_epse_I2,0.5)*(minus_eps_tr)))*(minus_eps_tr) + (gamma_damaged/pow(minus_epse_I2,0.5) - (gamma_damaged*(2*minus_eps22e)*(minus_eps_tr))/(2*pow(minus_epse_I2,1.5)))*(minus_eps11e) + (gamma_damaged*pow(minus_epse_I2,0.5))/(minus_eps_tr)))/3 - (2*(B - 1)*(lambda + 2*shear_modulus - ((gamma_damaged*pow(minus_epse_I2,0.5))/pow(minus_eps_tr,2.0) - (gamma_damaged*(2*minus_eps22e))/(2*pow(minus_epse_I2,0.5)*(minus_eps_tr)))*(minus_eps_tr) + (gamma_damaged/pow(minus_epse_I2,0.5) - (gamma_damaged*(2*minus_eps22e)*(minus_eps_tr))/(2*pow(minus_epse_I2,1.5)))*(minus_eps22e) + (gamma_damaged*(minus_eps_tr))/pow(minus_epse_I2,0.5) + (gamma_damaged*pow(minus_epse_I2,0.5))/(minus_eps_tr)))/3 - (2*B*((minus_eps22e)*(_a1/pow(minus_epse_I2,0.5) - (3*_a3*pow(minus_eps_tr,2.0))/pow(minus_epse_I2,1.5) + (3*_a3*(2*minus_eps22e)*pow(minus_eps_tr,3.0))/(2*pow(minus_epse_I2,2.5)) - (_a1*(2*minus_eps22e)*(minus_eps_tr))/(2*pow(minus_epse_I2,1.5))) - 2*_a2 - 2*_a0 + ((3*_a3)/pow(minus_epse_I2,0.5) - (_a1*pow(minus_epse_I2,0.5))/pow(minus_eps_tr,2.0) + (_a1*(2*minus_eps22e))/(2*pow(minus_epse_I2,0.5)*(minus_eps_tr)) - (3*_a3*(2*minus_eps22e)*(minus_eps_tr))/(2*pow(minus_epse_I2,1.5)))*(minus_eps_tr) + (_a1*(minus_eps_tr))/pow(minus_epse_I2,0.5) + (3*_a3*(minus_eps_tr))/pow(minus_epse_I2,0.5) + (_a1*pow(minus_epse_I2,0.5))/(minus_eps_tr) - (_a3*pow(minus_eps_tr,3.0))/pow(minus_epse_I2,1.5)))/3);
          jacobian(3,2) = pow(B,_m1)*_C_g*_dt*_m2*pow((B*((2*_a0 - (_a1*(minus_eps_tr))/pow(minus_epse_I2,0.5) + (_a3*pow(minus_eps_tr,3.0))/pow(minus_epse_I2,1.5))*(minus_eps11e) - ((3*_a3*(minus_eps_tr))/pow(minus_epse_I2,0.5) - 2*_a2 + (_a1*pow(minus_epse_I2,0.5))/(minus_eps_tr))*(minus_eps_tr)))/3 - (2*B*((2*_a0 - (_a1*(minus_eps_tr))/pow(minus_epse_I2,0.5) + (_a3*pow(minus_eps_tr,3.0))/pow(minus_epse_I2,1.5))*(minus_eps22e) - ((3*_a3*(minus_eps_tr))/pow(minus_epse_I2,0.5) - 2*_a2 + (_a1*pow(minus_epse_I2,0.5))/(minus_eps_tr))*(minus_eps_tr)))/3 + (nu*(B*((2*_a0 - (_a1*(minus_eps_tr))/pow(minus_epse_I2,0.5) + (_a3*pow(minus_eps_tr,3.0))/pow(minus_epse_I2,1.5))*(minus_eps11e) - ((3*_a3*(minus_eps_tr))/pow(minus_epse_I2,0.5) - 2*_a2 + (_a1*pow(minus_epse_I2,0.5))/(minus_eps_tr))*(minus_eps_tr)) + B*((2*_a0 - (_a1*(minus_eps_tr))/pow(minus_epse_I2,0.5) + (_a3*pow(minus_eps_tr,3.0))/pow(minus_epse_I2,1.5))*(minus_eps22e) - ((3*_a3*(minus_eps_tr))/pow(minus_epse_I2,0.5) - 2*_a2 + (_a1*pow(minus_epse_I2,0.5))/(minus_eps_tr))*(minus_eps_tr)) - (B - 1)*((2*shear_modulus + (gamma_damaged*(minus_eps_tr))/pow(minus_epse_I2,0.5))*(minus_eps11e) + (lambda + (gamma_damaged*pow(minus_epse_I2,0.5))/(minus_eps_tr))*(minus_eps_tr)) - (B - 1)*((2*shear_modulus + (gamma_damaged*(minus_eps_tr))/pow(minus_epse_I2,0.5))*(minus_eps22e) + (lambda + (gamma_damaged*pow(minus_epse_I2,0.5))/(minus_eps_tr))*(minus_eps_tr))))/3 - ((B - 1)*((2*shear_modulus + (gamma_damaged*(minus_eps_tr))/pow(minus_epse_I2,0.5))*(minus_eps11e) + (lambda + (gamma_damaged*pow(minus_epse_I2,0.5))/(minus_eps_tr))*(minus_eps_tr)))/3 + (2*(B - 1)*((2*shear_modulus + (gamma_damaged*(minus_eps_tr))/pow(minus_epse_I2,0.5))*(minus_eps22e) + (lambda + (gamma_damaged*pow(minus_epse_I2,0.5))/(minus_eps_tr))*(minus_eps_tr)))/3,_m2 - 1)*((nu*(B*(((3*_a3*(4*minus_eps12e)*pow(minus_eps_tr,3.0))/(2*pow(minus_epse_I2,2.5)) - (_a1*(4*minus_eps12e)*(minus_eps_tr))/(2*pow(minus_epse_I2,1.5)))*(minus_eps11e) + ((_a1*(4*minus_eps12e))/(2*pow(minus_epse_I2,0.5)*(minus_eps_tr)) - (3*_a3*(4*minus_eps12e)*(minus_eps_tr))/(2*pow(minus_epse_I2,1.5)))*(minus_eps_tr)) + B*(((3*_a3*(4*minus_eps12e)*pow(minus_eps_tr,3.0))/(2*pow(minus_epse_I2,2.5)) - (_a1*(4*minus_eps12e)*(minus_eps_tr))/(2*pow(minus_epse_I2,1.5)))*(minus_eps22e) + ((_a1*(4*minus_eps12e))/(2*pow(minus_epse_I2,0.5)*(minus_eps_tr)) - (3*_a3*(4*minus_eps12e)*(minus_eps_tr))/(2*pow(minus_epse_I2,1.5)))*(minus_eps_tr)) + (B - 1)*((gamma_damaged*(4*minus_eps12e))/(2*pow(minus_epse_I2,0.5)) - (gamma_damaged*(4*minus_eps12e)*(minus_eps11e)*(minus_eps_tr))/(2*pow(minus_epse_I2,1.5))) + (B - 1)*((gamma_damaged*(4*minus_eps12e))/(2*pow(minus_epse_I2,0.5)) - (gamma_damaged*(4*minus_eps12e)*(minus_eps22e)*(minus_eps_tr))/(2*pow(minus_epse_I2,1.5)))))/3 + (B*(((3*_a3*(4*minus_eps12e)*pow(minus_eps_tr,3.0))/(2*pow(minus_epse_I2,2.5)) - (_a1*(4*minus_eps12e)*(minus_eps_tr))/(2*pow(minus_epse_I2,1.5)))*(minus_eps11e) + ((_a1*(4*minus_eps12e))/(2*pow(minus_epse_I2,0.5)*(minus_eps_tr)) - (3*_a3*(4*minus_eps12e)*(minus_eps_tr))/(2*pow(minus_epse_I2,1.5)))*(minus_eps_tr)))/3 - (2*B*(((3*_a3*(4*minus_eps12e)*pow(minus_eps_tr,3.0))/(2*pow(minus_epse_I2,2.5)) - (_a1*(4*minus_eps12e)*(minus_eps_tr))/(2*pow(minus_epse_I2,1.5)))*(minus_eps22e) + ((_a1*(4*minus_eps12e))/(2*pow(minus_epse_I2,0.5)*(minus_eps_tr)) - (3*_a3*(4*minus_eps12e)*(minus_eps_tr))/(2*pow(minus_epse_I2,1.5)))*(minus_eps_tr)))/3 + ((B - 1)*((gamma_damaged*(4*minus_eps12e))/(2*pow(minus_epse_I2,0.5)) - (gamma_damaged*(4*minus_eps12e)*(minus_eps11e)*(minus_eps_tr))/(2*pow(minus_epse_I2,1.5))))/3 - (2*(B - 1)*((gamma_damaged*(4*minus_eps12e))/(2*pow(minus_epse_I2,0.5)) - (gamma_damaged*(4*minus_eps12e)*(minus_eps22e)*(minus_eps_tr))/(2*pow(minus_epse_I2,1.5))))/3);
          jacobian(3,3) = pow(B,_m1)*_C_g*_dt*_m2*((B*((minus_eps11e)*(_a1/pow(minus_epse_I2,0.5) - (3*_a3*pow(minus_eps_tr,2.0))/pow(minus_epse_I2,1.5) + (3*_a3*(2*minus_eps33e)*pow(minus_eps_tr,3.0))/(2*pow(minus_epse_I2,2.5)) - (_a1*(2*minus_eps33e)*(minus_eps_tr))/(2*pow(minus_epse_I2,1.5))) - 2*_a2 + ((3*_a3)/pow(minus_epse_I2,0.5) - (_a1*pow(minus_epse_I2,0.5))/pow(minus_eps_tr,2.0) + (_a1*(2*minus_eps33e))/(2*pow(minus_epse_I2,0.5)*(minus_eps_tr)) - (3*_a3*(2*minus_eps33e)*(minus_eps_tr))/(2*pow(minus_epse_I2,1.5)))*(minus_eps_tr) + (3*_a3*(minus_eps_tr))/pow(minus_epse_I2,0.5) + (_a1*pow(minus_epse_I2,0.5))/(minus_eps_tr)))/3 - (2*B*((minus_eps22e)*(_a1/pow(minus_epse_I2,0.5) - (3*_a3*pow(minus_eps_tr,2.0))/pow(minus_epse_I2,1.5) + (3*_a3*(2*minus_eps33e)*pow(minus_eps_tr,3.0))/(2*pow(minus_epse_I2,2.5)) - (_a1*(2*minus_eps33e)*(minus_eps_tr))/(2*pow(minus_epse_I2,1.5))) - 2*_a2 + ((3*_a3)/pow(minus_epse_I2,0.5) - (_a1*pow(minus_epse_I2,0.5))/pow(minus_eps_tr,2.0) + (_a1*(2*minus_eps33e))/(2*pow(minus_epse_I2,0.5)*(minus_eps_tr)) - (3*_a3*(2*minus_eps33e)*(minus_eps_tr))/(2*pow(minus_epse_I2,1.5)))*(minus_eps_tr) + (3*_a3*(minus_eps_tr))/pow(minus_epse_I2,0.5) + (_a1*pow(minus_epse_I2,0.5))/(minus_eps_tr)))/3 + ((B - 1)*(lambda - ((gamma_damaged*pow(minus_epse_I2,0.5))/pow(minus_eps_tr,2.0) - (gamma_damaged*(2*minus_eps33e))/(2*pow(minus_epse_I2,0.5)*(minus_eps_tr)))*(minus_eps_tr) + (gamma_damaged/pow(minus_epse_I2,0.5) - (gamma_damaged*(2*minus_eps33e)*(minus_eps_tr))/(2*pow(minus_epse_I2,1.5)))*(minus_eps11e) + (gamma_damaged*pow(minus_epse_I2,0.5))/(minus_eps_tr)))/3 - (2*(B - 1)*(lambda - ((gamma_damaged*pow(minus_epse_I2,0.5))/pow(minus_eps_tr,2.0) - (gamma_damaged*(2*minus_eps33e))/(2*pow(minus_epse_I2,0.5)*(minus_eps_tr)))*(minus_eps_tr) + (gamma_damaged/pow(minus_epse_I2,0.5) - (gamma_damaged*(2*minus_eps33e)*(minus_eps_tr))/(2*pow(minus_epse_I2,1.5)))*(minus_eps22e) + (gamma_damaged*pow(minus_epse_I2,0.5))/(minus_eps_tr)))/3 + (nu*(B*((minus_eps11e)*(_a1/pow(minus_epse_I2,0.5) - (3*_a3*pow(minus_eps_tr,2.0))/pow(minus_epse_I2,1.5) + (3*_a3*(2*minus_eps33e)*pow(minus_eps_tr,3.0))/(2*pow(minus_epse_I2,2.5)) - (_a1*(2*minus_eps33e)*(minus_eps_tr))/(2*pow(minus_epse_I2,1.5))) - 2*_a2 + ((3*_a3)/pow(minus_epse_I2,0.5) - (_a1*pow(minus_epse_I2,0.5))/pow(minus_eps_tr,2.0) + (_a1*(2*minus_eps33e))/(2*pow(minus_epse_I2,0.5)*(minus_eps_tr)) - (3*_a3*(2*minus_eps33e)*(minus_eps_tr))/(2*pow(minus_epse_I2,1.5)))*(minus_eps_tr) + (3*_a3*(minus_eps_tr))/pow(minus_epse_I2,0.5) + (_a1*pow(minus_epse_I2,0.5))/(minus_eps_tr)) + B*((minus_eps22e)*(_a1/pow(minus_epse_I2,0.5) - (3*_a3*pow(minus_eps_tr,2.0))/pow(minus_epse_I2,1.5) + (3*_a3*(2*minus_eps33e)*pow(minus_eps_tr,3.0))/(2*pow(minus_epse_I2,2.5)) - (_a1*(2*minus_eps33e)*(minus_eps_tr))/(2*pow(minus_epse_I2,1.5))) - 2*_a2 + ((3*_a3)/pow(minus_epse_I2,0.5) - (_a1*pow(minus_epse_I2,0.5))/pow(minus_eps_tr,2.0) + (_a1*(2*minus_eps33e))/(2*pow(minus_epse_I2,0.5)*(minus_eps_tr)) - (3*_a3*(2*minus_eps33e)*(minus_eps_tr))/(2*pow(minus_epse_I2,1.5)))*(minus_eps_tr) + (3*_a3*(minus_eps_tr))/pow(minus_epse_I2,0.5) + (_a1*pow(minus_epse_I2,0.5))/(minus_eps_tr)) + (B - 1)*(lambda - ((gamma_damaged*pow(minus_epse_I2,0.5))/pow(minus_eps_tr,2.0) - (gamma_damaged*(2*minus_eps33e))/(2*pow(minus_epse_I2,0.5)*(minus_eps_tr)))*(minus_eps_tr) + (gamma_damaged/pow(minus_epse_I2,0.5) - (gamma_damaged*(2*minus_eps33e)*(minus_eps_tr))/(2*pow(minus_epse_I2,1.5)))*(minus_eps11e) + (gamma_damaged*pow(minus_epse_I2,0.5))/(minus_eps_tr)) + (B - 1)*(lambda - ((gamma_damaged*pow(minus_epse_I2,0.5))/pow(minus_eps_tr,2.0) - (gamma_damaged*(2*minus_eps33e))/(2*pow(minus_epse_I2,0.5)*(minus_eps_tr)))*(minus_eps_tr) + (gamma_damaged/pow(minus_epse_I2,0.5) - (gamma_damaged*(2*minus_eps33e)*(minus_eps_tr))/(2*pow(minus_epse_I2,1.5)))*(minus_eps22e) + (gamma_damaged*pow(minus_epse_I2,0.5))/(minus_eps_tr))))/3)*pow((B*((2*_a0 - (_a1*(minus_eps_tr))/pow(minus_epse_I2,0.5) + (_a3*pow(minus_eps_tr,3.0))/pow(minus_epse_I2,1.5))*(minus_eps11e) - ((3*_a3*(minus_eps_tr))/pow(minus_epse_I2,0.5) - 2*_a2 + (_a1*pow(minus_epse_I2,0.5))/(minus_eps_tr))*(minus_eps_tr)))/3 - (2*B*((2*_a0 - (_a1*(minus_eps_tr))/pow(minus_epse_I2,0.5) + (_a3*pow(minus_eps_tr,3.0))/pow(minus_epse_I2,1.5))*(minus_eps22e) - ((3*_a3*(minus_eps_tr))/pow(minus_epse_I2,0.5) - 2*_a2 + (_a1*pow(minus_epse_I2,0.5))/(minus_eps_tr))*(minus_eps_tr)))/3 + (nu*(B*((2*_a0 - (_a1*(minus_eps_tr))/pow(minus_epse_I2,0.5) + (_a3*pow(minus_eps_tr,3.0))/pow(minus_epse_I2,1.5))*(minus_eps11e) - ((3*_a3*(minus_eps_tr))/pow(minus_epse_I2,0.5) - 2*_a2 + (_a1*pow(minus_epse_I2,0.5))/(minus_eps_tr))*(minus_eps_tr)) + B*((2*_a0 - (_a1*(minus_eps_tr))/pow(minus_epse_I2,0.5) + (_a3*pow(minus_eps_tr,3.0))/pow(minus_epse_I2,1.5))*(minus_eps22e) - ((3*_a3*(minus_eps_tr))/pow(minus_epse_I2,0.5) - 2*_a2 + (_a1*pow(minus_epse_I2,0.5))/(minus_eps_tr))*(minus_eps_tr)) - (B - 1)*((2*shear_modulus + (gamma_damaged*(minus_eps_tr))/pow(minus_epse_I2,0.5))*(minus_eps11e) + (lambda + (gamma_damaged*pow(minus_epse_I2,0.5))/(minus_eps_tr))*(minus_eps_tr)) - (B - 1)*((2*shear_modulus + (gamma_damaged*(minus_eps_tr))/pow(minus_epse_I2,0.5))*(minus_eps22e) + (lambda + (gamma_damaged*pow(minus_epse_I2,0.5))/(minus_eps_tr))*(minus_eps_tr))))/3 - ((B - 1)*((2*shear_modulus + (gamma_damaged*(minus_eps_tr))/pow(minus_epse_I2,0.5))*(minus_eps11e) + (lambda + (gamma_damaged*pow(minus_epse_I2,0.5))/(minus_eps_tr))*(minus_eps_tr)))/3 + (2*(B - 1)*((2*shear_modulus + (gamma_damaged*(minus_eps_tr))/pow(minus_epse_I2,0.5))*(minus_eps22e) + (lambda + (gamma_damaged*pow(minus_epse_I2,0.5))/(minus_eps_tr))*(minus_eps_tr)))/3,_m2 - 1) + 1;
      };   

      NestedSolve solver;
      NestedSolve::Value<> solution(4);
      solution << 0, 0, 0, 0;
      solver.setAbsoluteTolerance(1e-10);
      solver.setRelativeTolerance(1e-8);
      solver.nonlinear(solution, compute);

      //take solution
      Real eps11p_inc = solution(0);
      Real eps22p_inc = solution(1);
      Real eps12p_inc = solution(2);
      Real eps33p_inc = solution(3);

      //Compute eqv plastic strain
      //-----------------------------------------------------------------------------------//
      //1. Approximate the plastic strain rate: eps_p_dot_ij = eps_p_inc_ij / dt
      //2. Adopt the formulation: gamma_dot_eq = sqrt( 2 * eps_p_dot_ij * eps_p_dot_ij )
      //3. Compute the increment eqv plastic strain: gamma_eq_inc = gamma_dot_eq * dt
      //4. Add the increment to the previous value: gamma_eq = gamma_eq_old + gamma_eq_inc

      //1.
      Real eps11p_inc_rate = eps11p_inc / _dt;
      Real eps22p_inc_rate = eps22p_inc / _dt;
      Real eps12p_inc_rate = eps12p_inc / _dt;
      Real eps33p_inc_rate = eps33p_inc / _dt;

      //2.
      Real gamma_dot_eq = sqrt( 2 * ( eps11p_inc_rate * eps11p_inc_rate + 2 * eps12p_inc_rate * eps12p_inc_rate + eps22p_inc_rate * eps22p_inc_rate + eps33p_inc_rate * eps33p_inc_rate ) );

      //3.
      Real gamma_eq_inc = gamma_dot_eq * _dt;

      //4.
      _eqv_plastic_strain[_qp] = _eqv_plastic_strain_old[_qp] + gamma_eq_inc;
      //-----------------------------------------------------------------------------------//

      //save data
      //viscoelastic strain
      RankTwoTensor eps_p_out;
      eps_p_out(0,0) = eps11p_pre + eps11p_inc;
      eps_p_out(1,1) = eps22p_pre + eps22p_inc;
      eps_p_out(0,1) = eps12p_pre + eps12p_inc;
      eps_p_out(1,0) = eps12p_pre + eps12p_inc;
      eps_p_out(2,2) = eps33p_pre + eps33p_inc;
      _eps_p[_qp] = eps_p_out;

      //elastic strain
      RankTwoTensor eps_e_out;
      Real eps11e_out = eps11t - ( eps11p_pre + eps11p_inc );
      Real eps22e_out = eps22t - ( eps22p_pre + eps22p_inc );
      Real eps12e_out = eps12t - ( eps12p_pre + eps12p_inc );
      Real eps33e_out = eps33t - ( eps33p_pre + eps33p_inc );
      eps_e_out(0,0) = eps11e_out;
      eps_e_out(1,1) = eps22e_out;
      eps_e_out(0,1) = eps12e_out;
      eps_e_out(1,0) = eps12e_out;
      eps_e_out(2,2) = eps33e_out;
      _eps_e[_qp] = eps_e_out;

      ///update strain rate
      _principal_strain[_qp] = 0.5 * ( eps11e_out + eps22e_out ) + sqrt( 0.5 * 0.5 * ( eps11e_out - eps22e_out ) * ( eps11e_out - eps22e_out ) + 0.5 * 0.5 * ( 2 * eps12e_out ) * ( 2 * eps12e_out ) );

      //total strain
      RankTwoTensor eps_total_out;
      eps_total_out(0,0) = eps11t;
      eps_total_out(1,1) = eps22t;
      eps_total_out(0,1) = eps12t;
      eps_total_out(1,0) = eps12t;
      _eps_total[_qp] = eps_total_out;

      /*
        compute I1 I2 xi
      */

      //I1, I2, xi are updated
      
      Real I1_out = eps11e_out + eps22e_out + eps33e_out;
      Real I2_out = eps11e_out * eps11e_out + eps22e_out * eps22e_out + 2 * eps12e_out * eps12e_out + eps33e_out * eps33e_out;
      Real xi_out = I1_out / sqrt(I2_out);

      //save
      _I1[_qp] = I1_out;
      _I2[_qp] = I2_out;
      _xi[_qp] = xi_out; 

      //compute stress
      //sts_total, stress are updated
      //feed total stress
      RankTwoTensor stress_total_out;
      stress_total_out(0,0) = computeStressComps(1, 1, xi_out, I1_out, B_out, lambda_out, gamma_damaged_out, shear_modulus_out, eps11e_out, eps22e_out, eps12e_out, alpha_grad_x, alpha_grad_y, D);
      stress_total_out(1,1) = computeStressComps(2, 2, xi_out, I1_out, B_out, lambda_out, gamma_damaged_out, shear_modulus_out, eps11e_out, eps22e_out, eps12e_out, alpha_grad_x, alpha_grad_y, D);
      stress_total_out(0,1) = computeStressComps(1, 2, xi_out, I1_out, B_out, lambda_out, gamma_damaged_out, shear_modulus_out, eps11e_out, eps22e_out, eps12e_out, alpha_grad_x, alpha_grad_y, D);
      stress_total_out(1,0) = computeStressComps(1, 2, xi_out, I1_out, B_out, lambda_out, gamma_damaged_out, shear_modulus_out, eps11e_out, eps22e_out, eps12e_out, alpha_grad_x, alpha_grad_y, D);
      
      Real nu = lambda / ( 2 * ( lambda + shear_modulus ));
      stress_total_out(2,2) = nu * ( computeStressComps(1, 1, xi_out, I1_out, B_out, lambda_out, gamma_damaged_out, shear_modulus_out, eps11e_out, eps22e_out, eps12e_out, alpha_grad_x, alpha_grad_y, D) + computeStressComps(2, 2, xi_out, I1_out, B_out, lambda_out, gamma_damaged_out, shear_modulus_out, eps11e_out, eps22e_out, eps12e_out, alpha_grad_x, alpha_grad_y, D) );

      if ( _is_pressure_coupled ){
        stress_total_out(0,0) = stress_total_out(0,0) - _effec_sts_coeff * (*_pressure)[_qp];
        stress_total_out(1,1) = stress_total_out(1,1) - _effec_sts_coeff * (*_pressure)[_qp];
      }

      _sts_total[_qp] = stress_total_out;

      //Compute plastic work 
      // W_dot = sigma_ij * eps_p_dot_ij
      // W = W_old + W_dot * dt
      // Summation of all elements
      //-----------------------------------------------------------------------------------//

      //1.Compute sigma_ij
      Real sigma_11 = computeStressComps(1, 1, xi_out, I1_out, B_out, lambda_out, gamma_damaged_out, shear_modulus_out, eps11e_out, eps22e_out, eps12e_out, alpha_grad_x, alpha_grad_y, D);
      Real sigma_22 = computeStressComps(2, 2, xi_out, I1_out, B_out, lambda_out, gamma_damaged_out, shear_modulus_out, eps11e_out, eps22e_out, eps12e_out, alpha_grad_x, alpha_grad_y, D);
      Real sigma_12 = computeStressComps(1, 2, xi_out, I1_out, B_out, lambda_out, gamma_damaged_out, shear_modulus_out, eps11e_out, eps22e_out, eps12e_out, alpha_grad_x, alpha_grad_y, D);
      Real sigma_33 = nu * ( sigma_11 + sigma_22 );

      // std::cout<<sigma_11<<" "<<sigma_22<<" "<<sigma_12<<" "<<sigma_33<<" "<<std::endl;

      //2.Compute W_dot
      Real detJ = 541; //assume 25m triangle with equal length //hardcode!!
      Real W = 1.0; //assume constant value inside each element, the weight is 1. 
      Real W_dot = ( sigma_11 * eps11p_inc_rate + 2 * sigma_12 * eps12p_inc_rate + sigma_22 * eps22p_inc_rate + sigma_33 * eps33p_inc_rate ) * detJ * W;

      //3.Update W
      _plastic_work[_qp] = W_dot * _dt;

      //save plastic work rate
      _plastic_work_rate[_qp] = W_dot;

      //save resolved total stress
      _resolved_sigma_11[_qp] = sigma_11;
      _resolved_sigma_12[_qp] = sigma_12;
      _resolved_sigma_22[_qp] = sigma_22;
      _resolved_sigma_33[_qp] = sigma_33;

      //save resolved plastic strain rate
      _resolved_epsp_rate_11[_qp] = eps11p_inc_rate;
      _resolved_epsp_rate_12[_qp] = eps12p_inc_rate;
      _resolved_epsp_rate_22[_qp] = eps22p_inc_rate;
      _resolved_epsp_rate_33[_qp] = eps33p_inc_rate;

      //-----------------------------------------------------------------------------------//

      //feed stress change (relative to initial condition) to system
      RankTwoTensor stress_out;
      RankTwoTensor stress_initial = _static_initial_stress_tensor[_qp];
      stress_out(0,0) = stress_total_out(0,0) - stress_initial(0,0);
      stress_out(1,1) = stress_total_out(1,1) - stress_initial(1,1);
      stress_out(2,2) = stress_total_out(2,2) - stress_initial(2,2);
      stress_out(0,1) = stress_total_out(0,1) - stress_initial(0,1);
      stress_out(1,0) = stress_total_out(1,0) - stress_initial(0,1);

      _stress[_qp] = stress_out; //this needs to feed in stress increment relative to initial value

      // stress = C * e
      //_stress[_qp] = _elasticity_tensor[_qp] * _mechanical_strain[_qp];

      // Assign value for elastic strain, which is equal to the mechanical strain
      _elastic_strain[_qp] = _mechanical_strain[_qp];

      // Compute dstress_dstrain (must use explicit solver)
      // _Jacobian_mult[_qp] = _elasticity_tensor[_qp];
    
    }

  }
}

///Function: deltaij
Real 
ComputeDamageBreakageStressv2::deltaij(int i, int j)
{
  Real deltaij_out = 0.0;
  if ( i == j )
  {
    deltaij_out = 1.0;
  }
  else
  {
    deltaij_out = 0.0;
  }
  return deltaij_out;
}

/// Function: epsilonij - take component of elastic strain
Real 
ComputeDamageBreakageStressv2::epsilonij(int i, 
                                       int j,
                                       Real eps11e_in,
                                       Real eps22e_in,
                                       Real eps12e_in)
{ 
  //take elastic strain
  Real eps_e_out = 0.0;
  if ( i == 1 && j == 1 )
  {
    eps_e_out = eps11e_in;
  }
  else if ( i == 2 && j == 2 )
  {
    eps_e_out = eps22e_in;
  }
  else
  {
    eps_e_out = eps12e_in;
  }
  return eps_e_out;
}

/// Function: grad_alpha
Real 
ComputeDamageBreakageStressv2::grad_alpha(int i, 
                                          Real alpha_grad_x,
                                          Real alpha_grad_y)
{ 
  //take alpha grad
  Real alpha_grad_out = 0.0;
  if ( i == 1 )
  {
    alpha_grad_out = alpha_grad_x;
  }
  else
  {
    alpha_grad_out = alpha_grad_y;
  }
  return alpha_grad_out;
}

/// Function: compute stress components
Real 
ComputeDamageBreakageStressv2::computeStressComps(int i, 
                                                int j,
                                                Real xi_in,
                                                Real I1_in,
                                                Real B_in,
                                                Real lambda_in,
                                                Real gamma_damaged_in,
                                                Real shear_modulus_in,
                                                Real eps11e_in,
                                                Real eps22e_in,
                                                Real eps12e_in,
                                                Real alpha_grad_x,
                                                Real alpha_grad_y,
                                                Real D)
{
  //Retrieve parameters
  Real xi = xi_in;
  Real I1 = I1_in;
  Real B = B_in;
  Real lambda = lambda_in;
  Real gamma_damaged = gamma_damaged_in;
  Real shear_modulus = shear_modulus_in;

  //stress comps
  Real stresscomp_s_out;
  Real stresscomp_b_out;
  Real stresscomp;

  stresscomp_s_out = (lambda - gamma_damaged / xi) * I1 * deltaij(i,j) + ( 2 * shear_modulus - gamma_damaged * xi ) * epsilonij(i,j,eps11e_in,eps22e_in,eps12e_in) - D * grad_alpha(i,alpha_grad_x,alpha_grad_y) * grad_alpha(j,alpha_grad_x,alpha_grad_y);
  stresscomp_b_out = (2 * _a2 + _a1 / xi + 3 * _a3 * xi) * I1 * deltaij(i,j) + ( 2 * _a0 + _a1 * xi - _a3 * pow(xi,3) ) * epsilonij(i,j,eps11e_in,eps22e_in,eps12e_in);

  //
  stresscomp = ( 1 - B ) * stresscomp_s_out + B * stresscomp_b_out;

  return stresscomp;

}

///Function to compute initial strain based on initial stress 
void
ComputeDamageBreakageStressv2::setupInitial()
{
  ///For isotropic material with all components of stress subject to small strain we consider 
  ///tensile/compressive stress leads to only tensile/compressive strain, shear stress produce
  ///shear strain: 
  ///eps_ii = 1/E * ( sigma_ii - nu * ( sigma_jj + sigma_kk) )
  ///eps_ij = 1/G * sigma_ij

  /// lambda (first lame const)
  _lambda[_qp] = _lambda_o;
  /// mu (shear modulus)
  _shear_modulus[_qp] = _shear_modulus_o;
  /// gamma_damaged (damage modulus)
  _gamma_damaged[_qp] = 0.0;

  //allpha, B
  _alpha_damagedvar[_qp] = 0.0;
  _B[_qp] = 0.0;

  //Convert (lambda_o,shear_modulus_o) to (youngs_modulus_o,poisson_ratio_o)
  Real youngs_modulus_o = _shear_modulus_o * ( 3 * _lambda_o + 2 * _shear_modulus_o ) / ( _lambda_o + _shear_modulus_o );
  Real poisson_ratio_o = _lambda_o / ( 2 * ( _lambda_o + _shear_modulus_o ));

  //Convert (lambda_o,shear_modulus_o) to (shear_wave_speed_o,pressure_wave_speed_o)
  Real density_o = _density[_qp];
  Real shear_wave_speed_o = sqrt( ( _shear_modulus_o ) / ( density_o ) );
  Real pressure_wave_speed_o = sqrt( ( _lambda_o + 2 * _shear_modulus_o ) / ( density_o ) );

  //save
  _shear_wave_speed[_qp] = shear_wave_speed_o;
  _pressure_wave_speed[_qp] = pressure_wave_speed_o;

  //Get stress components
  RankTwoTensor stress_initial = _static_initial_stress_tensor[_qp];
  Real sts11_init = stress_initial(0,0);
  Real sts12_init = stress_initial(0,1);
  Real sts22_init = stress_initial(1,1);
  
  //Note the presence of sts33 in plane strain problem
  Real sts33_init = poisson_ratio_o * ( sts11_init + sts22_init );

  //In https://www.fracturemechanics.org/plane.html it is given:
  //eps11 = 1 / youngs_modulus_o ( ( 1 - poisson_ratio_o ^ 2) sigma_xx - poisson_ratio_o * ( 1 + poisson_ratio_o ) * sigma_yy ) (1)
  //      = 1 / youngs_modulus_o ( sigma_xx - poisson_ratio_o ^ 2 * sigma_xx - poisson_ratio_o * sigma_yy - poisson_ratio_o ^ 2 * sigma_yy)
  //this is equivalent to the following expression:
  //eps11_init = 1.0 / youngs_modulus_o * ( ( 1 + poisson_ratio_o ) * sts11_init - poisson_ratio_o * ( sts11_init + sts22_init + sts33_init ) ); (2)
  //           = 1.0 / youngs_modulus_o * ( sts_init + poisson_ratio_o * sts11_init - poisson_ratio_o * sts11_init - poisson_ratio_o * sts22_init - poisson_ratio_o ^ 2 * sigma_xx - poisson_ratio_o ^ 2 * sigma_yy);
  //Assume sts33_init = poisson_ratio_o * ( sts11_init + sts22_init );
  //Now we want to use sts33_init = 0.5 * ( sts11_init + sts22_init ), so we should use equation (1) instead

  //Compute strain components
  Real eps11_init = 1.0 / youngs_modulus_o * ( ( 1 + poisson_ratio_o ) * sts11_init - poisson_ratio_o * ( sts11_init + sts22_init + sts33_init ) );
  Real eps22_init = 1.0 / youngs_modulus_o * ( ( 1 + poisson_ratio_o ) * sts22_init - poisson_ratio_o * ( sts11_init + sts22_init + sts33_init ) );
  Real eps12_init = 1.0 / youngs_modulus_o * ( ( 1 + poisson_ratio_o ) * sts12_init                                                              );

  //-------------------------------------------------------------------------------------------------------------------------------//
  //Initially we are at elastic region, eps33_init = eps_elastic = - eps_plastic = 0                                               //
  //So below we only compute 11 22 12 components, but notice the solving procedue should include out-of-plane strain components 33 //
  //when visco-elastic strain is invoked                                                                                           //
  //-------------------------------------------------------------------------------------------------------------------------------//

  //Compute xi, I1, I2
  Real I1_init = eps11_init + eps22_init;
  Real I2_init = eps11_init * eps11_init + eps22_init * eps22_init + 2 * eps12_init * eps12_init;
  Real xi_init = I1_init / sqrt( I2_init );

  //Compute eps
  //eps_p
  _eps_p[_qp](0,0) = 0.0; _eps_p[_qp](0,1) = 0.0; 
  _eps_p[_qp](1,0) = 0.0; _eps_p[_qp](1,1) = 0.0;
  //eps_e
  _eps_e[_qp](0,0) = eps11_init; _eps_e[_qp](0,1) = eps12_init; 
  _eps_e[_qp](1,0) = eps12_init; _eps_e[_qp](1,1) = eps22_init;
  //eps_total
  _eps_total[_qp](0,0) = eps11_init; _eps_total[_qp](0,1) = eps12_init;
  _eps_total[_qp](1,0) = eps12_init; _eps_total[_qp](1,1) = eps22_init;
  //sts_total
  _sts_total[_qp] = stress_initial;

  //I1
  _I1[_qp] = I1_init;
  //I2
  _I2[_qp] = I2_init;
  //xi
  _xi[_qp] = xi_init;
}