# Datos generales ################################
# Problem_name
*gendata(Problem_type)
# Solver_type
*gendata(Solver_type)
# Tolerance
*gendata(Tolerance)
# Max_steps
*gendata(Max_steps,int)
# Gauss_points_quantity
*gendata(Gauss_points_quantity,int)
# Inverse_strategy
*gendata(Inverse_method)
# Malla ################################
# Dimension
*ndime
# Nodos por elemento
*nnode
# Numero de elementos
*nelem
# Materiales ###########################
# Numero de materiales
*nmats
*set var NDIME=Operation(ndime)
# Listado de materiales
*loop materials
*matnum *matprop(Thermal_conductivity,real) *matprop(Mass_density,real) *matprop(Specific_heat_capacity,real) *matprop(M,real) *matprop(E,real) *matprop(V,real)
*end
# Nodos ################################
# Numero de nodos
*npoin
# Listado de nodos
*loop nodes
*nodesnum *nodescoord
*end nodes
# Listado de elementos
*loop elems
*elemsnum *elemsconec *elemstypename
*end elems
# Materiales de elementos
*loop elems
*elemsnum *elemsmat 
*end elems
*if(strcasecmp(GenData(Problem_type),"Calor")==0)
# Temperaturas #########################
*Set Cond Temperature_node *nodes
# Numero de condiciones
*condnumentities
# Listado de condiciones
*loop nodes *OnlyInCond
*NodesNum *cond(Temperature,real)
*end
# Terminos fuente ######################
*if(NDIME==1)
# Superficie lineal
*Set Cond Source_line *elems
# Numero de condiciones
*condnumentities
# Listado de condiciones
# Element Heat
*loop elems *OnlyInCond
*ElemsNum *cond(Heat,real)
*end
*endif
*if(NDIME==2)
# Superficie planar
*Set Cond Source_surface *elems
# Numero de condiciones
*condnumentities
# Listado de condiciones
# Element Heat
*loop elems *OnlyInCond
*ElemsNum *cond(Heat,real)
*end
*endif
*if(NDIME==3)
# Fuente volumétrica
*Set Cond Source_volume *elems
# Numero de condiciones
*condnumentities
# Listado de condiciones
# Element Heat
*loop elems *OnlyInCond
*ElemsNum *cond(Heat,real)
*end
*endif
*else
# Estrés en X
*Set Cond Stress_X *nodes
# Numero de condiciones
*condnumentities
# Listado de condiciones
*loop nodes *OnlyInCond
*NodesNum *cond(Stressx,real)
*end
*if(NDIME>1)
# Estrés en Y
*Set Cond Stress_Y *nodes
# Numero de condiciones
*condnumentities
# Listado de condiciones
*loop nodes *OnlyInCond
*NodesNum *cond(Stressy,real)
*end
*endif
*if(NDIME>2)
# Estrés en Z
*Set Cond Stress_Z *nodes
# Numero de condiciones
*condnumentities
# Listado de condiciones
*loop nodes *OnlyInCond
*NodesNum *cond(Stressz,real)
*end
*endif